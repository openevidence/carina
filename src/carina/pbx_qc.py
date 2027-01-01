"""Assembly QC and expressed-gene completeness evaluation against Panbiota `.pbx` atlases."""
from __future__ import annotations

import gzip
import os
import re
from pathlib import Path
from typing import Any

import numpy as np

from carina._pbx import PbxError, PbxReader, is_pbx_source, open_pbx

__all__ = [
    "PbxError",
    "PbxReader",
    "is_pbx_source",
    "load_pbx",
    "read_pbx_genes",
    "evaluate_assembly_against_pbx",
]

_BASE_ENC = np.full(256, -1, dtype=np.int8)
_BASE_ENC[ord("A")] = _BASE_ENC[ord("a")] = 0
_BASE_ENC[ord("C")] = _BASE_ENC[ord("c")] = 1
_BASE_ENC[ord("G")] = _BASE_ENC[ord("g")] = 2
_BASE_ENC[ord("T")] = _BASE_ENC[ord("t")] = 3


def _open_text_maybe_gz(path: str | os.PathLike[str]):
    p = os.fspath(path)
    if p.lower().endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, "r", encoding="utf-8", errors="replace")


def _iter_fasta(path: str | os.PathLike[str]):
    name = None
    chunks: list[str] = []
    with _open_text_maybe_gz(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
        if name is not None:
            yield name, "".join(chunks)


def _canonical_kmers_u64(seq: str, k: int) -> np.ndarray:
    """Return unique canonical `k`-mers (`1 <= k <= 31`) of `seq` as uint64 array."""
    if k < 1 or k > 31:
        raise ValueError(f"k must be in 1..31, got {k}")
    n = len(seq)
    if n < k:
        return np.empty(0, dtype=np.uint64)
    codes = _BASE_ENC[np.frombuffer(seq.encode("ascii", errors="ignore"), dtype=np.uint8)]
    if codes.size < k:
        return np.empty(0, dtype=np.uint64)
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    run = 0
    out: list[int] = []
    for c in codes.tolist():
        if c < 0:
            fwd = rev = run = 0
            continue
        fwd = ((fwd << 2) | c) & mask
        rev = (rev >> 2) | ((3 - c) << shift)
        run += 1
        if run >= k:
            out.append(fwd if fwd <= rev else rev)
    if not out:
        return np.empty(0, dtype=np.uint64)
    return np.unique(np.asarray(out, dtype=np.uint64))


def _extract_pbx_fields(reader: Any, *, load_counts: bool) -> dict[str, Any]:
    """Read gene/metadata arrays from either `PbxReader` or `panbiota_atlas.PbxFile`."""
    if isinstance(reader, PbxReader):
        names = reader.gene_names()
        ids = reader.gene_ids()
        detected = reader.gene_detected()
        meta = dict(reader.meta)
        n_cells = int(reader.n_cells)
        n_genes = int(reader.n_genes)
        blocks = sorted(reader.blocks.keys())
        counts_csc = reader.read_counts_csc_arrays() if load_counts else None
    else:
        names = list(reader.gene_names()) if callable(getattr(reader, "gene_names", None)) else list(reader.gene_names)
        ids = list(reader.gene_ids()) if callable(getattr(reader, "gene_ids", None)) else list(getattr(reader, "gene_ids", names))
        if len(set(ids)) != len(ids):
            raise PbxError(f"Duplicate gene/id entries detected in .pbx ({len(ids)} total, {len(set(ids))} unique)")
        if callable(getattr(reader, "gene_detected", None)):
            detected = np.asarray(reader.gene_detected(), dtype=np.uint32)
        elif hasattr(reader, "blocks") and "gene/detected" in reader.blocks and hasattr(reader, "_read_block"):
            detected = np.asarray(next(iter(reader._read_block("gene/detected").values())), dtype=np.uint32)
        else:
            with PbxReader(reader.path) as fb:
                detected = fb.gene_detected()
        meta = dict(getattr(reader, "meta", {}))
        n_cells = int(reader.n_cells)
        n_genes = int(reader.n_genes)
        blocks = sorted(getattr(reader, "blocks", {}).keys())
        counts_csc = None
        if load_counts:
            with PbxReader(reader.path) as fb:
                counts_csc = fb.read_counts_csc_arrays()
    out: dict[str, Any] = {
        "n_cells": n_cells,
        "n_genes": n_genes,
        "meta": meta,
        "gene_names": names,
        "gene_ids": ids,
        "gene_detected": detected,
        "blocks": blocks,
    }
    if load_counts:
        out["counts_csc"] = counts_csc
    return out


def load_pbx(
    source: str | os.PathLike[str],
    *,
    load_counts: bool = False,
    prefer_panbiota_atlas: bool = True,
) -> dict[str, Any]:
    """Load gene metadata, detection counts, and optional sparse CSC counts from a `.pbx` file or URL."""
    reader = open_pbx(source, prefer_panbiota_atlas=prefer_panbiota_atlas)
    try:
        return _extract_pbx_fields(reader, load_counts=load_counts)
    finally:
        if hasattr(reader, "close"):
            reader.close()


def read_pbx_genes(
    source: str | os.PathLike[str],
    *,
    prefer_panbiota_atlas: bool = True,
) -> list[dict[str, Any]]:
    """Return per-gene `{name, id, detected, detected_frac}` records from a `.pbx` file or URL."""
    data = load_pbx(source, load_counts=False, prefer_panbiota_atlas=prefer_panbiota_atlas)
    n_cells = max(1, int(data["n_cells"]))
    det = data["gene_detected"]
    return [
        {
            "name": name,
            "id": gid,
            "detected": int(det[i]),
            "detected_frac": round(float(det[i]) / float(n_cells), 6),
        }
        for i, (name, gid) in enumerate(zip(data["gene_names"], data["gene_ids"]))
    ]


def _parse_gtf_genes_by_contig(path: str | os.PathLike[str]) -> dict[str, set[str]]:
    """Map contig name -> set of gene_name / gene_id tokens from a GTF or GFF3 file."""
    by_ctg: dict[str, set[str]] = {}
    attr_re = re.compile(r'(?:gene_name|gene_id|Name|ID)[\s=]+"?([^";\s]+)"?')
    with _open_text_maybe_gz(path) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            parts = raw.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ctg = parts[0]
            attrs = parts[8]
            hits = attr_re.findall(attrs)
            if hits:
                s = by_ctg.setdefault(ctg, set())
                for h in hits:
                    s.add(h)
    return by_ctg


def _assembly_stats(assembly_fasta: str | os.PathLike[str]) -> tuple[dict[str, Any], list[tuple[str, str]]]:
    contigs: list[tuple[str, str]] = list(_iter_fasta(assembly_fasta))
    lens = sorted((len(s) for _, s in contigs), reverse=True)
    tot = int(sum(lens))
    gc = 0
    acgt = 0
    for _, s in contigs:
        u = s.upper()
        gc += u.count("G") + u.count("C")
        acgt += u.count("A") + u.count("C") + u.count("G") + u.count("T")
    acc = 0
    n50 = 0
    for L in lens:
        acc += L
        if acc * 2 >= tot:
            n50 = L
            break
    stats = {
        "n_contigs": len(contigs),
        "assembly_bp": tot,
        "n50_bp": n50,
        "max_contig_bp": lens[0] if lens else 0,
        "gc_frac": round(gc / acgt, 6) if acgt > 0 else 0.0,
    }
    return stats, contigs


def evaluate_assembly_against_pbx(
    assembly_fasta: str | os.PathLike[str],
    pbx_source: str | os.PathLike[str],
    *,
    transcripts_fasta: str | os.PathLike[str] | None = None,
    annotation_gtf: str | os.PathLike[str] | None = None,
    k: int = 21,
    min_kmer_frac: float = 0.5,
    top_n: int = 25,
    prefer_panbiota_atlas: bool = True,
) -> dict[str, Any]:
    """Evaluate a genome assembly FASTA against a Panbiota `.pbx` single-cell atlas.

    Always reports deterministic assembly geometry + `.pbx` atlas summary (`n_cells`,
    `n_genes`, `n_detected_genes`, `top_expressed_genes`, `meta`). When `transcripts_fasta`
    is supplied, computes exact canonical `k`-mer expressed-gene recovery against the
    assembled contigs. When `annotation_gtf` is supplied, cross-checks annotated contig
    gene intervals against expressed `.pbx` genes.
    """
    if isinstance(min_kmer_frac, bool):
        raise ValueError(f"min_kmer_frac must be a finite float in [0.0, 1.0], got {min_kmer_frac!r}")
    try:
        min_kf = float(min_kmer_frac)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"min_kmer_frac must be a finite float in [0.0, 1.0], got {min_kmer_frac!r}") from exc
    if not np.isfinite(min_kf) or min_kf < 0.0 or min_kf > 1.0:
        raise ValueError(f"min_kmer_frac must be finite and within [0.0, 1.0], got {min_kmer_frac!r}")
    min_kmer_frac = min_kf
    asm_stats, contigs = _assembly_stats(assembly_fasta)
    pbx = load_pbx(pbx_source, load_counts=False, prefer_panbiota_atlas=prefer_panbiota_atlas)
    det = pbx["gene_detected"]
    names = pbx["gene_names"]
    ids = pbx["gene_ids"]
    n_cells = int(pbx["n_cells"])
    n_genes = int(pbx["n_genes"])
    n_detected = int(np.count_nonzero(det > 0))

    order = sorted(range(n_genes), key=lambda i: (-int(det[i]), names[i]))
    top_genes = [
        {
            "name": names[i],
            "id": ids[i],
            "detected": int(det[i]),
            "detected_frac": round(float(det[i]) / float(max(1, n_cells)), 6),
        }
        for i in order[: max(0, int(top_n))]
        if int(det[i]) > 0
    ]

    result: dict[str, Any] = {
        "assembly_fasta": os.fspath(assembly_fasta),
        "pbx_source": os.fspath(pbx_source),
        **asm_stats,
        "n_cells": n_cells,
        "n_genes": n_genes,
        "n_detected_genes": n_detected,
        "meta": pbx["meta"],
        "top_expressed_genes": top_genes,
    }

    if transcripts_fasta is not None:
        # Build sorted canonical k-mer set over the assembled contigs
        ctg_parts = [_canonical_kmers_u64(seq, k) for _, seq in contigs]
        ctg_kmers = np.unique(np.concatenate(ctg_parts)) if ctg_parts else np.empty(0, dtype=np.uint64)

        tx_seqs: dict[str, str] = {}
        for hdr, seq in _iter_fasta(transcripts_fasta):
            toks = hdr.split()
            if not toks:
                continue
            tok = toks[0]
            # Keep longest transcript sequence per gene symbol/ID token
            if tok not in tx_seqs or len(seq) > len(tx_seqs[tok]):
                tx_seqs[tok] = seq

        expressed_with_tx = 0
        expressed_recovered = 0
        top_with_tx = 0
        top_recovered = 0
        missing_top: list[str] = []
        top_set = {g["name"] for g in top_genes} | {g["id"] for g in top_genes}

        for i in order:
            if int(det[i]) <= 0:
                break
            seq = tx_seqs.get(names[i]) or tx_seqs.get(ids[i])
            if seq is None:
                continue
            expressed_with_tx += 1
            t_kmers = _canonical_kmers_u64(seq, k)
            if t_kmers.size == 0 or ctg_kmers.size == 0:
                frac = 0.0
            else:
                idx = np.searchsorted(ctg_kmers, t_kmers)
                hits = int(np.count_nonzero((idx < ctg_kmers.size) & (ctg_kmers[np.minimum(idx, ctg_kmers.size - 1)] == t_kmers)))
                frac = hits / float(t_kmers.size)
            ok = frac >= float(min_kmer_frac)
            if ok:
                expressed_recovered += 1
            is_top = (names[i] in top_set) or (ids[i] in top_set)
            if is_top:
                top_with_tx += 1
                if ok:
                    top_recovered += 1
                else:
                    missing_top.append(names[i])

        result["transcript_kmer_qc"] = {
            "k": int(k),
            "min_kmer_frac": float(min_kmer_frac),
            "n_expressed_with_transcript": expressed_with_tx,
            "n_expressed_recovered": expressed_recovered,
            "expressed_gene_recovery_frac": round(expressed_recovered / expressed_with_tx, 6) if expressed_with_tx > 0 else None,
            "n_top_with_transcript": top_with_tx,
            "n_top_recovered": top_recovered,
            "top_expressed_recovery_frac": round(top_recovered / top_with_tx, 6) if top_with_tx > 0 else None,
            "missing_top_expressed_genes": missing_top,
        }

    if annotation_gtf is not None:
        by_ctg = _parse_gtf_genes_by_contig(annotation_gtf)
        asm_names = {hdr.split()[0] for hdr, _ in contigs if hdr.split()}
        present_tokens: set[str] = set()
        for ctg in asm_names:
            present_tokens.update(by_ctg.get(ctg, ()))
        matched = 0
        for i in range(n_genes):
            if int(det[i]) > 0 and (names[i] in present_tokens or ids[i] in present_tokens):
                matched += 1
        result["annotation_qc"] = {
            "n_contigs_annotated": len(asm_names & set(by_ctg.keys())),
            "n_expressed_genes_on_assembly": matched,
            "expressed_gene_annotation_frac": round(matched / n_detected, 6) if n_detected > 0 else None,
        }

    return result
