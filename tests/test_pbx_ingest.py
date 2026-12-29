"""Self-contained CI tests for CARINA's zero-dependency Panbiota `.pbx` reader & QC API."""
from __future__ import annotations

import base64
import json
import struct
import zlib
from pathlib import Path

import numpy as np
import pytest

from carina import (
    PbxError,
    PbxReader,
    evaluate_assembly_against_pbx,
    is_pbx_source,
    load_pbx,
    read_pbx_genes,
)
from carina.cli import main as cli_main

MAGIC = b"PBX1\x00\x00\x00\x00"
HEADER = struct.Struct("<8sHHIQIIIIIIQII")


def _deflate_raw(raw: bytes) -> bytes:
    co = zlib.compressobj(level=6, method=zlib.DEFLATED, wbits=-15)
    return co.compress(raw) + co.flush()


def _shuffle(arr: np.ndarray) -> bytes:
    b = np.ascontiguousarray(arr).view(np.uint8)
    w = arr.dtype.itemsize
    if w == 1:
        return b.tobytes()
    return np.ascontiguousarray(b.reshape(-1, w).T).tobytes()


def _pad8(buf: bytearray) -> None:
    rem = len(buf) & 7
    if rem:
        buf.extend(b"\x00" * (8 - rem))


def _write_synthetic_pbx(
    path: Path,
    *,
    gene_names: list[str],
    gene_ids: list[str],
    counts_dense: np.ndarray,
    include_gene_detected_block: bool = True,
    meta: dict | None = None,
) -> Path:
    """Build a spec-compliant PBX1 v1 binary file from scratch (pure stdlib + numpy)."""
    n_cells, n_genes = counts_dense.shape
    assert len(gene_names) == n_genes and len(gene_ids) == n_genes

    data = bytearray()
    blocks: list[dict] = []

    def add_block(name: str, btype: str, arrays_spec: list[tuple[str, str, list[int], str | None, bytes]]) -> None:
        _pad8(data)
        off = len(data)
        raw = bytearray()
        arr_meta = []
        for aname, dtype, shape, flt, payload in arrays_spec:
            at = len(raw)
            raw.extend(payload)
            entry = {"name": aname, "dtype": dtype, "shape": shape, "at": at, "bytes": len(payload)}
            if flt:
                entry["filter"] = flt
            arr_meta.append(entry)
        raw_bytes = bytes(raw)
        packed = _deflate_raw(raw_bytes)
        crc = zlib.crc32(packed) & 0xFFFFFFFF
        data.extend(packed)
        blocks.append({
            "name": name,
            "type": btype,
            "codec": 2,
            "offset": off,
            "size": len(packed),
            "raw": len(raw_bytes),
            "crc": crc,
            "arrays": arr_meta,
        })

    # cell/barcode & cell/xy
    barcodes_b = "\n".join(f"CELL_{i:04d}" for i in range(n_cells)).encode("utf-8")
    add_block("cell/barcode", "cell", [("barcode", "utf8", [n_cells], None, barcodes_b)])
    xy = np.arange(n_cells * 2, dtype="<f4").reshape(n_cells, 2) * 0.25
    add_block("cell/xy", "view", [("xy", "f32", [n_cells, 2], "shuffle", _shuffle(xy))])

    # gene/name, gene/id, optional gene/detected
    add_block("gene/name", "gene", [("name", "utf8", [n_genes], None, "\n".join(gene_names).encode("utf-8"))])
    add_block("gene/id", "gene", [("id", "utf8", [n_genes], None, "\n".join(gene_ids).encode("utf-8"))])
    if include_gene_detected_block:
        det = np.count_nonzero(counts_dense > 0.5, axis=0).astype("<u4")
        add_block("gene/detected", "gene", [("detected", "u32", [n_genes], "shuffle", _shuffle(det))])

    # Build 1 deflate-raw gene shard using dictionary + 1 escape value (> 255 dictionary slots test)
    dict_vals = np.array([1.0, 2.0, 5.0], dtype="<f4")
    val_to_code = {1.0: 0, 2.0: 1, 5.0: 2}
    sizes = np.zeros(n_genes, dtype="<u4")
    idxs: list[int] = []
    codes: list[int] = []
    escapes: list[float] = []
    for g in range(n_genes):
        nz = np.flatnonzero(counts_dense[:, g] != 0.0)
        sizes[g] = len(nz)
        for c_i in nz.tolist():
            v = float(counts_dense[c_i, g])
            idxs.append(int(c_i))
            if v in val_to_code:
                codes.append(val_to_code[v])
            else:
                codes.append(255)
                escapes.append(v)
    idx_arr = np.asarray(idxs, dtype="<u2")
    gaps = np.empty_like(idx_arr)
    if idx_arr.size > 0:
        gaps[0] = idx_arr[0]
        gaps[1:] = (idx_arr[1:].astype(np.int32) - idx_arr[:-1].astype(np.int32)) & 0xFFFF
    shard_raw = (
        _shuffle(sizes)
        + _shuffle(gaps)
        + np.asarray(codes, dtype=np.uint8).tobytes()
        + (_shuffle(np.asarray(escapes, dtype="<f4")) if escapes else b"")
    )
    shard_packed = _deflate_raw(shard_raw)
    _pad8(data)
    sh_off = len(data)
    data.extend(shard_packed)

    directory = {
        "format": "pbx",
        "version": 1,
        "meta": meta or {"accession": "SYNTH_001", "species": "test_species", "modality": "rna", "matrix": "molecule counts"},
        "blocks": blocks,
        "counts": {
            "dictionary": base64.b64encode(dict_vals.tobytes()).decode("ascii"),
            "escape": 255,
            "genes": {
                "codec": 2,
                "index_width": 2,
                "start": [0, n_genes],
                "offset": [sh_off],
                "size": [len(shard_packed)],
                "raw": [len(shard_raw)],
                "values": [len(idxs)],
                "crc": [zlib.crc32(shard_packed) & 0xFFFFFFFF],
            },
        },
    }
    dir_raw = json.dumps(directory, separators=(",", ":")).encode("utf-8")
    dir_packed = _deflate_raw(dir_raw)
    dir_crc = zlib.crc32(dir_packed) & 0xFFFFFFFF
    dir_offset = 64
    data_offset = (dir_offset + len(dir_packed) + 7) & ~7
    pad_between = data_offset - (dir_offset + len(dir_packed))
    file_length = data_offset + len(data)
    front_length = data_offset

    hdr_wo_crc = struct.pack(
        "<8sHHIQIIIIIIQI",
        MAGIC, 1, 64, 0, n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_length, front_length,
    )
    hdr_crc = zlib.crc32(hdr_wo_crc) & 0xFFFFFFFF
    header = HEADER.pack(
        MAGIC, 1, 64, 0, n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_length, front_length, hdr_crc,
    )
    assert len(header) == 64
    with open(path, "wb") as fh:
        fh.write(header)
        fh.write(dir_packed)
        fh.write(b"\x00" * pad_between)
        fh.write(data)
    return path


def test_pbx_reader_zero_dep_roundtrip_and_detected_fallback(tmp_path: Path) -> None:
    counts = np.array(
        [
            [1.0, 0.0, 7.5, 0.25],
            [2.0, 5.0, 0.0, 0.0],
            [0.0, 1.0, 2.0, 0.0],
            [5.0, 0.0, 0.0, 0.0],
            [1.0, 1.0, 1.0, 0.0],
        ],
        dtype=np.float32,
    )
    names = ["ACTB", "GAPDH", "SOX2", "LOW_RESIDUE"]
    ids = ["ENSG0001", "ENSG0002", "ENSG0003", "ENSG0004"]

    p_with = _write_synthetic_pbx(tmp_path / "with_det.pbx", gene_names=names, gene_ids=ids, counts_dense=counts, include_gene_detected_block=True)
    p_no = _write_synthetic_pbx(tmp_path / "no_det.pbx", gene_names=names, gene_ids=ids, counts_dense=counts, include_gene_detected_block=False)

    assert is_pbx_source(p_with)
    assert not is_pbx_source(tmp_path / "not_a_pbx.fasta")

    for p in (p_with, p_no):
        d = load_pbx(p, load_counts=True, prefer_panbiota_atlas=False)
        assert d["n_cells"] == 5 and d["n_genes"] == 4
        assert d["gene_names"] == names
        assert d["gene_ids"] == ids
        # LOW_RESIDUE has 0.25 <= 0.5, so detected == 0 per PBX spec!
        np.testing.assert_array_equal(d["gene_detected"], np.array([4, 3, 3, 0], dtype=np.uint32))
        data, indices, indptr, shape = d["counts_csc"]
        assert shape == (5, 4)
        recon = np.zeros(shape, dtype=np.float32)
        for g in range(4):
            for k in range(indptr[g], indptr[g + 1]):
                recon[indices[k], g] = data[k]
        np.testing.assert_array_equal(recon, counts)

    genes = read_pbx_genes(p_with, prefer_panbiota_atlas=False)
    assert genes[0] == {"name": "ACTB", "id": "ENSG0001", "detected": 4, "detected_frac": 0.8}
    assert genes[3]["detected"] == 0


def test_pbx_qc_api_and_cli_with_transcripts_and_gtf(tmp_path: Path, capsys) -> None:
    rng = np.random.default_rng(42)
    bases = np.array(list("ACGT"))
    g_seqs = ["".join(rng.choice(bases, size=300)) for _ in range(4)]
    # Assembly contains genes 0, 1, 2 (gene 2 on reverse strand!) and omits gene 3
    comp = str.maketrans("ACGT", "TGCA")
    rc2 = g_seqs[2].translate(comp)[::-1]
    pad = "".join(rng.choice(bases, size=200))
    asm_fa = tmp_path / "asm.fasta"
    asm_fa.write_text(f">ctg1\n{pad}{g_seqs[0]}{pad}{g_seqs[1]}{pad}\n>ctg2\n{pad}{rc2}{pad}\n")

    tx_fa = tmp_path / "tx.fasta"
    names = ["GENE_A", "GENE_B", "GENE_C", "GENE_MISS"]
    ids = ["G0", "G1", "G2", "G3"]
    tx_fa.write_text("".join(f">{nm} transcript\n{sq}\n" for nm, sq in zip(names, g_seqs)))

    gtf = tmp_path / "ann.gtf"
    gtf.write_text(
        'ctg1\tsim\tgene\t201\t500\t.\t+\t.\tgene_id "G0"; gene_name "GENE_A";\n'
        'ctg1\tsim\tgene\t701\t1000\t.\t+\t.\tgene_id "G1"; gene_name "GENE_B";\n'
        'ctg2\tsim\tgene\t201\t500\t.\t-\t.\tgene_id "G2"; gene_name "GENE_C";\n'
        'ctg_absent\tsim\tgene\t1\t300\t.\t+\t.\tgene_id "G3"; gene_name "GENE_MISS";\n'
    )

    counts = np.array([[5.0, 2.0, 1.0, 1.0], [5.0, 1.0, 1.0, 0.0], [2.0, 1.0, 0.0, 1.0]], dtype=np.float32)
    pbx_p = _write_synthetic_pbx(tmp_path / "atlas.pbx", gene_names=names, gene_ids=ids, counts_dense=counts)

    rep = evaluate_assembly_against_pbx(
        asm_fa, pbx_p, transcripts_fasta=tx_fa, annotation_gtf=gtf, k=21, prefer_panbiota_atlas=False
    )
    assert rep["n_contigs"] == 2
    assert rep["n_cells"] == 3 and rep["n_genes"] == 4 and rep["n_detected_genes"] == 4
    assert rep["top_expressed_genes"][0]["name"] == "GENE_A"
    assert rep["transcript_kmer_qc"]["n_expressed_with_transcript"] == 4
    assert rep["transcript_kmer_qc"]["n_expressed_recovered"] == 3
    assert rep["transcript_kmer_qc"]["expressed_gene_recovery_frac"] == 0.75
    assert rep["transcript_kmer_qc"]["missing_top_expressed_genes"] == ["GENE_MISS"]
    assert rep["annotation_qc"]["n_expressed_genes_on_assembly"] == 3
    assert rep["annotation_qc"]["expressed_gene_annotation_frac"] == 0.75

    out_json = tmp_path / "qc.json"
    rc = cli_main(["pbx-qc", str(asm_fa), str(pbx_p), "--transcripts", str(tx_fa), "--json", str(out_json)])
    assert rc == 0
    cli_rep = json.loads(out_json.read_text())
    assert cli_rep["transcript_kmer_qc"]["n_expressed_recovered"] == 3
    assert json.loads(capsys.readouterr().out)["n_detected_genes"] == 4


def test_pbx_strict_crc_and_truncation_errors(tmp_path: Path) -> None:
    counts = np.array([[1.0, 2.0], [0.0, 1.0]], dtype=np.float32)
    good = _write_synthetic_pbx(tmp_path / "good.pbx", gene_names=["A", "B"], gene_ids=["A", "B"], counts_dense=counts)
    raw = bytearray(good.read_bytes())

    # 1. Bad magic
    p_mag = tmp_path / "bad_magic.pbx"
    b = bytearray(raw); b[0] = ord("X"); p_mag.write_bytes(b)
    with pytest.raises(PbxError, match="Not a PBX"):
        load_pbx(p_mag, prefer_panbiota_atlas=False)

    # 2. Header CRC-32 mismatch
    p_hcrc = tmp_path / "bad_hcrc.pbx"
    b = bytearray(raw); b[63] ^= 0xFF; p_hcrc.write_bytes(b)
    with pytest.raises(PbxError, match="header CRC-32"):
        load_pbx(p_hcrc, prefer_panbiota_atlas=False)

    # 3. Directory CRC-32 mismatch
    p_dcrc = tmp_path / "bad_dcrc.pbx"
    b = bytearray(raw); b[65] ^= 0xFF; p_dcrc.write_bytes(b)
    with pytest.raises(PbxError, match="directory CRC-32"):
        load_pbx(p_dcrc, prefer_panbiota_atlas=False)

    # 4. Truncated file
    p_trunc = tmp_path / "trunc.pbx"
    p_trunc.write_bytes(raw[:-4])
    with pytest.raises(PbxError, match="Truncated PBX"):
        load_pbx(p_trunc, prefer_panbiota_atlas=False)

    # 5. Corrupted data block CRC-32
    p_bcrc = tmp_path / "bad_bcrc.pbx"
    b = bytearray(raw); b[-2] ^= 0xFF; p_bcrc.write_bytes(b)
    with pytest.raises(PbxError, match="CRC-32 mismatch"):
        load_pbx(p_bcrc, load_counts=True, prefer_panbiota_atlas=False)


def test_pbx_td349_edge_cases_oob_proteomics_nan_and_https(tmp_path: Path) -> None:
    """TD-349: uint32 OOB raises PbxError, proteomics NaN preserved, uppercase HTTPS:// recognized."""
    assert is_pbx_source("HTTPS://example.org/atlas/SAMPLE.PBX?sig=1")
    # Proteomics NaN preservation & finite detection count
    prot = np.array([[10.5, np.nan], [0.2, 5.0]], dtype=np.float32)
    p_prot = _write_synthetic_pbx(
        tmp_path / "prot.pbx",
        gene_names=["P1", "P2"],
        gene_ids=["Q00001", "Q00002"],
        counts_dense=prot,
        include_gene_detected_block=False,
        meta={"accession": "PXD_TEST", "modality": "proteomics", "measure": "LFQ"},
    )
    d = load_pbx(p_prot, load_counts=True, prefer_panbiota_atlas=False)
    # P1 has 2 finite measurements (10.5 and 0.2); P2 has 1 finite + 1 NaN -> detected == [2, 1]
    np.testing.assert_array_equal(d["gene_detected"], np.array([2, 1], dtype=np.uint32))
    vals = d["counts_csc"][0]
    assert np.isnan(vals).sum() == 1

    # uint32 OOB index raises PbxError
    from carina._pbx import _decode_shard
    sizes = np.array([1], dtype="<u4")
    gaps = np.array([99], dtype="<u4")
    raw = _shuffle(sizes) + _shuffle(gaps) + np.array([0], dtype=np.uint8).tobytes()
    lut = np.zeros(256, dtype=np.float32); lut[0] = 1.0
    with pytest.raises(PbxError, match="out of bounds"):
        _decode_shard(raw, 1, 1, 4, lut, axis_limit=5)


def test_pbx_t413_hostile_header_shape_overflow_and_held_back_stripping(tmp_path: Path) -> None:
    """T-413/TD-359/TD-365: hostile 0x80000005 header, shape overflow, and held-back trajectory stripping."""
    counts = np.array([[1.0, 2.0], [0.0, 1.0]], dtype=np.float32)
    good = _write_synthetic_pbx(
        tmp_path / "hb.pbx",
        gene_names=["G1", "G2"],
        gene_ids=["G1", "G2"],
        counts_dense=counts,
        meta={"accession": "HB_01", "flow": {"legacy": 1}, "tools": {"rheon": "0.1", "vernier": "1.0"}},
    )
    d = load_pbx(good, prefer_panbiota_atlas=False)
    assert "flow" not in d["meta"]
    assert "rheon" not in d["meta"].get("tools", {})
    assert d["meta"]["tools"]["vernier"] == "1.0"

    raw = bytearray(good.read_bytes())
    h = list(HEADER.unpack(raw[:64]))
    h[4] = 0x80000005
    wo = struct.pack("<8sHHIQIIIIIIQI", *h[:13])
    h[13] = zlib.crc32(wo) & 0xFFFFFFFF
    raw[:64] = HEADER.pack(*h)
    p_hostile = tmp_path / "hostile_0x80000005.pbx"
    p_hostile.write_bytes(raw)
    with pytest.raises(PbxError, match="exceeds int32 bound"):
        load_pbx(p_hostile, prefer_panbiota_atlas=False)

    from carina._pbx import _decode_array
    with pytest.raises(PbxError, match="declared bytes|out of bounds"):
        _decode_array(b"\x00" * 16, {"name": "bad", "dtype": "f32", "shape": [1000000, 1000000], "at": 0, "bytes": 16})


def test_pbx_rejects_deflate_bomb_and_duplicate_gene_ids(tmp_path: Path) -> None:
    import time
    from carina._pbx import CODEC_DEFLATE, _decompress

    # 1. Pre-allocation RFC-1951 1032:1 deflate-bomb guard must reject 10 GB claim in < 50 ms
    tiny = zlib.compress(b"\x00" * 16)[2:-4]
    t0 = time.perf_counter()
    with pytest.raises(PbxError, match="RFC 1951|1032:1"):
        _decompress(tiny, CODEC_DEFLATE, 10**10)
    assert (time.perf_counter() - t0) < 0.05

    # 2. Duplicate gene/id entries must raise PbxError loudly
    p = tmp_path / "dup_genes.pbx"
    _write_synthetic_pbx(
        p,
        gene_names=["G1", "G2"],
        gene_ids=["ENSG_DUP", "ENSG_DUP"],
        counts_dense=np.array([[10, 5], [2, 0]], dtype=np.uint32),
    )
    with pytest.raises(PbxError, match="Duplicate gene/id"):
        load_pbx(p)


def test_pbx_rejects_hostile_shard_starts_and_empty_fasta_hdr(tmp_path: Path) -> None:
    from carina._pbx import _decode_shard, _validate_shard_table

    lut = np.zeros(256, dtype=np.float32)
    with pytest.raises(PbxError, match="Malformed PBX shard"):
        _decode_shard(b"\x00" * 32, rows=-2, nnz=0, width=2, lut=lut, axis_limit=5)
    with pytest.raises(PbxError, match="do not cover axis"):
        _validate_shard_table({"start": [0, 2], "offset": [0], "size": [1], "raw": [1], "crc": [0], "values": [0]}, 6, "gene")
    with pytest.raises(PbxError, match="not monotonic"):
        _validate_shard_table({"start": [0, 4, 2, 6], "offset": [0, 1, 2], "size": [1, 1, 1], "raw": [1, 1, 1], "crc": [0, 0, 0], "values": [0, 0, 0]}, 6, "gene")

    # Empty FASTA header must not crash with IndexError
    p_pbx = tmp_path / "ok.pbx"
    _write_synthetic_pbx(p_pbx, gene_names=["G1", "G2"], gene_ids=["ID1", "ID2"], counts_dense=np.array([[3, 0], [1, 2]], dtype=np.uint32))
    asm = tmp_path / "asm.fa"
    asm.write_text(">\n" + "ACGT" * 20 + "\n>ctg1\n" + "ACGT" * 25 + "\n")
    tx = tmp_path / "tx.fa"
    tx.write_text(">\nACGTACGT\n>G1\n" + "ACGT" * 20 + "\n")
    res = evaluate_assembly_against_pbx(asm, p_pbx, transcripts_fasta=tx, k=15)
    assert res["n_contigs"] == 2
