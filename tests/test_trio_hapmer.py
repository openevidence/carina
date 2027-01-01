"""Truth-scored unit and integration tests for trio and duo hap-mer phasing and native uBAM ingestion."""
from __future__ import annotations

import hashlib
import struct
import subprocess
import sys
import zlib
from pathlib import Path

import numpy as np

from carina import assemble, find_or_build_core


def _rand_dna(rng: np.random.Generator, n: int) -> str:
    return "".join(rng.choice(list("ACGT"), size=n))


def _mutate(rng: np.random.Generator, seq: str, rate: float) -> str:
    arr = list(seq)
    n_mut = max(1, int(round(len(arr) * rate)))
    pos = rng.choice(len(arr), size=min(n_mut, len(arr)), replace=False)
    for p in pos:
        opts = [b for b in "ACGT" if b != arr[p]]
        arr[p] = str(rng.choice(opts))
    return "".join(arr)


def _revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _sample_long(rng: np.random.Generator, seqs: list[str], cov: float, rlen: int, err: float) -> list[tuple[str, str, str]]:
    out: list[tuple[str, str, str]] = []
    idx = 0
    for seq in seqs:
        L = len(seq)
        n = max(4, int(round(cov * L / rlen)))
        for _ in range(n):
            pos = int(rng.integers(0, max(1, L - rlen)))
            s = seq[pos : pos + rlen]
            if rng.random() < 0.5:
                s = _revcomp(s)
            if err > 0:
                s = _mutate(rng, s, err)
            out.append((f"r{idx}", s, "I" * len(s)))
            idx += 1
    return out


def _sample_short_pe(rng: np.random.Generator, seqs: list[str], cov: float, err: float = 0.002) -> list[tuple[str, str, str]]:
    out: list[tuple[str, str, str]] = []
    idx = 0
    for seq in seqs:
        L = len(seq)
        n_pairs = int(round(cov * L / 300.0))
        for _ in range(n_pairs):
            pos = int(rng.integers(0, L - 360))
            frag = seq[pos : pos + 360]
            out.append((f"s{idx}/1", _mutate(rng, frag[:150], err), "I" * 150))
            out.append((f"s{idx}/2", _mutate(rng, _revcomp(frag[-150:]), err), "I" * 150))
            idx += 1
    return out


def _write_fq(path: Path, reads: list[tuple[str, str, str]]) -> None:
    with open(path, "w") as f:
        for name, seq, qual in reads:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def _write_ubam(path: Path, reads: list[tuple[str, str, str]]) -> None:
    nt16 = {"=": 0, "A": 1, "C": 2, "M": 3, "G": 4, "R": 5, "S": 6, "V": 7, "T": 8, "N": 15}
    buf = bytearray()
    buf += b"BAM\x01"
    hdr = b"@HD\tVN:1.6\tSO:unknown\n"
    buf += struct.pack("<I", len(hdr)) + hdr + struct.pack("<i", 0)
    for name, seq, qual in reads:
        rn = name.encode("ascii") + b"\x00"
        L = len(seq)
        packed = bytearray((L + 1) // 2)
        for i, ch in enumerate(seq):
            v = nt16.get(ch.upper(), 15)
            if (i & 1) == 0:
                packed[i >> 1] |= v << 4
            else:
                packed[i >> 1] |= v
        qbytes = bytes(max(0, min(93, ord(c) - 33)) for c in qual)
        core = struct.pack("<iiBBHHHiiii", -1, -1, len(rn), 0, 4680, 0, 4, L, -1, -1, 0)
        rec = core + rn + bytes(packed) + qbytes
        buf += struct.pack("<I", len(rec)) + rec

    def _bgzf_block(raw: bytes) -> bytes:
        comp = zlib.compressobj(6, zlib.DEFLATED, -15)
        cdata = comp.compress(raw) + comp.flush()
        bsize = len(cdata) + 26 - 1
        hdr_b = struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, bsize)
        crc = zlib.crc32(raw) & 0xFFFFFFFF
        return hdr_b + cdata + struct.pack("<II", crc, len(raw))

    raw_bytes = bytes(buf)
    with open(path, "wb") as f:
        for off in range(0, len(raw_bytes), 65000):
            f.write(_bgzf_block(raw_bytes[off : off + 65000]))
        f.write(_bgzf_block(b""))


def _kmers31(seq: str) -> set[str]:
    rc = _revcomp(seq)
    L = len(seq)
    out = set()
    for i in range(L - 30):
        k1 = seq[i : i + 31]
        k2 = rc[L - 31 - i : L - i]
        out.add(k1 if k1 < k2 else k2)
    return out


def _read_fa(path: Path) -> list[str]:
    seqs, cur = [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
        elif line.strip():
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def _purity(fa: Path, pat_u: set[str], mat_u: set[str]) -> tuple[int, int, float, float]:
    seqs = _read_fa(fa)
    tot_bp = sum(len(s) for s in seqs)
    p_tot = m_tot = wrong = 0
    for s in seqs:
        ks = _kmers31(s)
        np_ = len(ks & pat_u)
        nm_ = len(ks & mat_u)
        p_tot += np_
        m_tot += nm_
        wrong += min(np_, nm_)
    denom = p_tot + m_tot
    mix = (100.0 * wrong / denom) if denom else 0.0
    pat_pct = (100.0 * p_tot / denom) if denom else 0.0
    return len(seqs), tot_bp, mix, pat_pct


def test_trio_duo_short_parents_ubam_and_purity(tmp_path: Path) -> None:
    """Truth-31mer-scored verification of full trio (HiFi & Illumina 2x150 parents), mother-only duo, and bit-exact uBAM."""
    rng = np.random.default_rng(40401)
    base = _rand_dna(rng, 250000)
    p1 = _mutate(rng, base, 0.001)
    p2 = _mutate(rng, base, 0.001)
    m1 = _mutate(rng, base, 0.001)
    m2 = _mutate(rng, base, 0.001)
    pat_u = _kmers31(p1) - (_kmers31(m1) | _kmers31(m2))
    mat_u = _kmers31(m1) - (_kmers31(p1) | _kmers31(p2))

    child_reads = _sample_long(rng, [p1, m1], cov=15.0, rlen=10000, err=0.001)
    pat_reads = _sample_long(rng, [p1, p2], cov=15.0, rlen=10000, err=0.001)
    mat_reads = _sample_long(rng, [m1, m2], cov=15.0, rlen=10000, err=0.001)

    child_fq = tmp_path / "child.fq"
    child_ubam = tmp_path / "child.ubam"
    pat_fq = tmp_path / "pat.fq"
    mat_fq = tmp_path / "mat.fq"
    _write_fq(child_fq, child_reads)
    _write_ubam(child_ubam, child_reads)
    _write_fq(pat_fq, pat_reads)
    _write_fq(mat_fq, mat_reads)

    # 1. Full trio (HiFi parents)
    res_t = assemble(
        child_fq, tmp_path / "trio.fa",
        paternal=pat_fq, maternal=mat_fq,
        out_hap1=tmp_path / "trio_h1.fa", out_hap2=tmp_path / "trio_h2.fa",
        threads=8,
    )
    assert res_t.trio_mode == "full_trio"
    assert res_t.stats["pat_hapmers"] > 0 and res_t.stats["mat_hapmers"] > 0
    _, bp1, mix1, pat1 = _purity(tmp_path / "trio_h1.fa", pat_u, mat_u)
    _, bp2, mix2, pat2 = _purity(tmp_path / "trio_h2.fa", pat_u, mat_u)
    assert bp1 >= 240000 and bp2 >= 240000
    assert mix1 <= 2.0 and mix2 <= 2.0
    assert pat1 >= 98.0 and (100.0 - pat2) >= 98.0

    # 2. Native uBAM == FASTQ bit-exact across combined, hap1, and hap2
    assemble(
        child_ubam, tmp_path / "ubam.fa",
        paternal=pat_fq, maternal=mat_fq,
        out_hap1=tmp_path / "ubam_h1.fa", out_hap2=tmp_path / "ubam_h2.fa",
        threads=8,
    )
    for a, b in (("trio.fa", "ubam.fa"), ("trio_h1.fa", "ubam_h1.fa"), ("trio_h2.fa", "ubam_h2.fa")):
        assert hashlib.sha256((tmp_path / a).read_bytes()).hexdigest() == hashlib.sha256((tmp_path / b).read_bytes()).hexdigest()

    # 3. Full trio with Illumina 2x150 short-read parents (20x/hap)
    pat_sr = tmp_path / "pat_sr.fq"
    mat_sr = tmp_path / "mat_sr.fq"
    _write_fq(pat_sr, _sample_short_pe(rng, [p1, p2], cov=20.0, err=0.002))
    _write_fq(mat_sr, _sample_short_pe(rng, [m1, m2], cov=20.0, err=0.002))
    assemble(
        child_fq, tmp_path / "sr.fa",
        paternal=pat_sr, maternal=mat_sr,
        out_hap1=tmp_path / "sr_h1.fa", out_hap2=tmp_path / "sr_h2.fa",
        threads=8,
    )
    _, sbp1, smix1, spat1 = _purity(tmp_path / "sr_h1.fa", pat_u, mat_u)
    _, sbp2, smix2, spat2 = _purity(tmp_path / "sr_h2.fa", pat_u, mat_u)
    assert sbp1 >= 240000 and sbp2 >= 240000
    assert smix1 <= 2.0 and smix2 <= 2.0
    assert spat1 >= 98.0 and (100.0 - spat2) >= 98.0

    # 4. Mother-only duo at 0.10% het (explicit truth-scored purity + active cuts)
    res_dm = assemble(
        child_fq, tmp_path / "duo_mat.fa",
        maternal=mat_fq,
        out_hap1=tmp_path / "duo_mat_h1.fa", out_hap2=tmp_path / "duo_mat_h2.fa",
        threads=8,
    )
    assert res_dm.trio_mode == "duo_maternal" and res_dm.stats["pat_hapmers"] > 0 and res_dm.stats["mat_hapmers"] > 0
    _, dbp1, dmix1, dpat1 = _purity(tmp_path / "duo_mat_h1.fa", pat_u, mat_u)
    _, dbp2, dmix2, dpat2 = _purity(tmp_path / "duo_mat_h2.fa", pat_u, mat_u)
    assert dbp1 >= 240000 and dbp2 >= 240000
    assert dmix1 <= 3.0 and dmix2 <= 3.0
    assert dpat1 >= 97.0 and (100.0 - dpat2) >= 97.0


def test_trio_uneven_density_and_half_identical_truth_scored(tmp_path: Path) -> None:
    """Full trio cleanly separates both an uneven-SNP-density diploid and a half-identical ROH diploid."""
    rng = np.random.default_rng(40409)
    base = _rand_dna(rng, 300000)

    # A. Uneven density: 0.25% het on [0..100k], 0.0% ROH on [100k..160k], 0.25% het on [160k..300k]
    def _uneven(b: str) -> str:
        return _mutate(rng, b[:100000], 0.0025) + b[100000:160000] + _mutate(rng, b[160000:], 0.0025)

    p1, p2, m1, m2 = (_uneven(base) for _ in range(4))
    pat_u = _kmers31(p1) - (_kmers31(m1) | _kmers31(m2))
    mat_u = _kmers31(m1) - (_kmers31(p1) | _kmers31(p2))
    c_fq, p_fq, m_fq = tmp_path / "uc.fq", tmp_path / "up.fq", tmp_path / "um.fq"
    _write_fq(c_fq, _sample_long(rng, [p1, m1], cov=15.0, rlen=10000, err=0.001))
    _write_fq(p_fq, _sample_long(rng, [p1, p2], cov=15.0, rlen=10000, err=0.001))
    _write_fq(m_fq, _sample_long(rng, [m1, m2], cov=15.0, rlen=10000, err=0.001))
    assemble(c_fq, tmp_path / "u.fa", paternal=p_fq, maternal=m_fq,
             out_hap1=tmp_path / "u_h1.fa", out_hap2=tmp_path / "u_h2.fa", threads=8)
    _, ubp1, umix1, upat1 = _purity(tmp_path / "u_h1.fa", pat_u, mat_u)
    _, ubp2, umix2, upat2 = _purity(tmp_path / "u_h2.fa", pat_u, mat_u)
    assert ubp1 >= 285000 and ubp2 >= 285000
    assert umix1 <= 3.0 and umix2 <= 3.0
    assert upat1 >= 97.0 and (100.0 - upat2) >= 97.0

    # B. Half-identical ROH family: [0..150k] completely identical, [150k..300k] 0.15% het
    def _half(b: str) -> str:
        return b[:150000] + _mutate(rng, b[150000:], 0.0015)

    hp1, hp2, hm1, hm2 = (_half(base) for _ in range(4))
    hpat_u = _kmers31(hp1) - (_kmers31(hm1) | _kmers31(hm2))
    hmat_u = _kmers31(hm1) - (_kmers31(hp1) | _kmers31(hp2))
    hc_fq, hp_fq, hm_fq = tmp_path / "hc.fq", tmp_path / "hp.fq", tmp_path / "hm.fq"
    _write_fq(hc_fq, _sample_long(rng, [hp1, hm1], cov=15.0, rlen=10000, err=0.001))
    _write_fq(hp_fq, _sample_long(rng, [hp1, hp2], cov=15.0, rlen=10000, err=0.001))
    _write_fq(hm_fq, _sample_long(rng, [hm1, hm2], cov=15.0, rlen=10000, err=0.001))
    assemble(hc_fq, tmp_path / "h.fa", paternal=hp_fq, maternal=hm_fq,
             out_hap1=tmp_path / "h_h1.fa", out_hap2=tmp_path / "h_h2.fa", threads=8)
    _, hbp1, hmix1, hpat1 = _purity(tmp_path / "h_h1.fa", hpat_u, hmat_u)
    _, hbp2, hmix2, hpat2 = _purity(tmp_path / "h_h2.fa", hpat_u, hmat_u)
    assert hbp1 >= 280000 and hbp2 >= 280000
    assert hmix1 <= 3.0 and hmix2 <= 3.0
    assert hpat1 >= 97.0 and (100.0 - hpat2) >= 97.0


def test_trio_shallow_wrong_and_bad_inputs_exit_2(tmp_path: Path) -> None:
    """Shallow (3x/5x), wrong/unrelated, empty, missing, or corrupt parental files and short-read child+parents exit 2."""
    core = str(find_or_build_core())
    rng = np.random.default_rng(40403)
    base = _rand_dna(rng, 120000)
    unrelated = _rand_dna(rng, 120000)
    p1 = _mutate(rng, base, 0.001)
    p2 = _mutate(rng, base, 0.001)
    m1 = _mutate(rng, base, 0.001)
    m2 = _mutate(rng, base, 0.001)

    child_fq = tmp_path / "c.fq"
    pat_3x = tmp_path / "p3x.fq"
    mat_3x = tmp_path / "m3x.fq"
    pat_5x = tmp_path / "p5x.fq"
    mat_5x = tmp_path / "m5x.fq"
    pat_ok = tmp_path / "pok.fq"
    mat_ok = tmp_path / "mok.fq"
    wrong_par = tmp_path / "wrong.fq"
    sr_fq = tmp_path / "sr.fq"
    empty_fq = tmp_path / "empty.fq"
    bad_gz = tmp_path / "bad.fq.gz"

    _write_fq(child_fq, _sample_long(rng, [p1, m1], cov=15.0, rlen=10000, err=0.001))
    _write_fq(pat_3x, _sample_long(rng, [p1, p2], cov=3.0, rlen=10000, err=0.001))
    _write_fq(mat_3x, _sample_long(rng, [m1, m2], cov=3.0, rlen=10000, err=0.001))
    _write_fq(pat_5x, _sample_long(rng, [p1, p2], cov=5.0, rlen=10000, err=0.001))
    _write_fq(mat_5x, _sample_long(rng, [m1, m2], cov=5.0, rlen=10000, err=0.001))
    _write_fq(pat_ok, _sample_long(rng, [p1, p2], cov=15.0, rlen=10000, err=0.001))
    _write_fq(mat_ok, _sample_long(rng, [m1, m2], cov=15.0, rlen=10000, err=0.001))
    _write_fq(wrong_par, _sample_long(rng, [unrelated, _mutate(rng, unrelated, 0.001)], cov=15.0, rlen=10000, err=0.001))
    _write_fq(sr_fq, _sample_short_pe(rng, [p1], cov=20.0))
    empty_fq.write_text("")
    bad_gz.write_bytes(b"\x1f\x8b\x08\x00corrupt")

    for cmd in (
        [core, "--reads", str(child_fq), "--paternal", str(pat_3x), "--maternal", str(mat_3x), "--out", str(tmp_path / "o1.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(pat_5x), "--maternal", str(mat_5x), "--out", str(tmp_path / "o1b.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(wrong_par), "--maternal", str(mat_ok), "--out", str(tmp_path / "o1c.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(tmp_path / "missing.fq"), "--out", str(tmp_path / "o2.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(empty_fq), "--out", str(tmp_path / "o3.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(bad_gz), "--out", str(tmp_path / "o4.fa")],
        [core, "--reads", str(sr_fq), "--paternal", str(pat_ok), "--out", str(tmp_path / "o5.fa")],
        [sys.executable, "-m", "carina.cli", "assemble", "--reads", str(child_fq), "--paternal", str(bad_gz), "--out", str(tmp_path / "o6.fa")],
    ):
        r = subprocess.run(cmd, capture_output=True, text=True)
        assert r.returncode == 2, f"Expected exit 2 for {cmd}, got {r.returncode}: {r.stderr}"


def test_mixed_length_ubam_peek_order_independent(tmp_path: Path) -> None:
    """Mixed-length uBAM acceptance and output must not depend on the 1,000-record boundary."""
    rng = np.random.default_rng(73)
    ref = _rand_dna(rng, 50000)
    reads: list[tuple[str, str, str]] = []
    for i, length in enumerate([500] * 1000 + [2000] * 1000):
        start = int(rng.integers(0, len(ref) - length + 1))
        seq = ref[start : start + length]
        if int(rng.integers(0, 2)):
            seq = _revcomp(seq)
        reads.append((f"q{i}", seq, "I" * length))
    swapped = list(reads)
    swapped[999], swapped[1000] = swapped[1000], swapped[999]

    bam_1001 = tmp_path / "mixed_1001.bam"
    bam_1000 = tmp_path / "mixed_1000.bam"
    fq_1001 = tmp_path / "mixed_1001.fq"
    short_bam = tmp_path / "short_only.bam"
    trunc_bam = tmp_path / "truncated.bam"
    empty_bam = tmp_path / "empty.bam"

    _write_ubam(bam_1001, reads)
    _write_ubam(bam_1000, swapped)
    _write_fq(fq_1001, reads)
    _write_ubam(short_bam, reads[:1000])
    short_bytes = short_bam.read_bytes()
    trunc_bam.write_bytes(short_bytes[: len(short_bytes) // 2])
    _write_ubam(empty_bam, [])

    res_1001 = assemble(bam_1001, tmp_path / "out_1001.fa", threads=2)
    res_1000 = assemble(bam_1000, tmp_path / "out_1000.fa", threads=2)
    res_fq = assemble(fq_1001, tmp_path / "out_fq.fa", threads=2)
    res_empty = assemble(empty_bam, tmp_path / "out_empty.fa", threads=2)

    assert res_1001.mode == res_1000.mode == res_fq.mode == "external_mem_sharded_wgs"
    assert res_1001.n_contigs >= 1 and res_1001.total_bp > 0
    assert res_1001.fasta_path.read_bytes() == res_1000.fasta_path.read_bytes() == res_fq.fasta_path.read_bytes()
    assert res_empty.n_contigs == 0

    core = str(find_or_build_core())
    r_short = subprocess.run([core, "-1", str(short_bam), "-o", str(tmp_path / "o_short.fa"), "-t", "2"], capture_output=True, text=True)
    assert r_short.returncode == 2
    r_trunc = subprocess.run([core, "-1", str(trunc_bam), "-o", str(tmp_path / "o_trunc.fa"), "-t", "2"], capture_output=True, text=True)
    assert r_trunc.returncode == 2


def test_trio_parental_n_bases_skipped_and_rc_invariant(tmp_path: Path) -> None:
    """N/IUPAC bases in parental reads are skipped by Trio 31-mer counting (not turned into A) and remain RC-invariant."""
    rng = np.random.default_rng(60602)
    base = _rand_dna(rng, 160000)
    p1 = _mutate(rng, base, 0.001)
    p2 = _mutate(rng, base, 0.001)
    m1 = _mutate(rng, base, 0.001)
    m2 = _mutate(rng, base, 0.001)

    child_reads = _sample_long(rng, [p1, m1], cov=15.0, rlen=10000, err=0.001)
    pat_reads = _sample_long(rng, [p1, p2], cov=15.0, rlen=10000, err=0.001)

    # Sample identical maternal read intervals ONCE, then mask 40 loci with 5-bp N/IUPAC tracts on the exact same reads
    m1_masked = list(m1)
    for k in range(40):
        pos = 2000 + k * 3500
        m1_masked[pos : pos + 5] = list("NNRYN")
    m1_n = "".join(m1_masked)

    def _rc_iupac(s: str) -> str:
        trans = str.maketrans("ACGTacgt", "TGCAtgca")
        return "".join(c.translate(trans) if c in "ACGTacgt" else "N" for c in reversed(s))

    mat_clean_reads: list[tuple[str, str, str]] = []
    mat_n_reads: list[tuple[str, str, str]] = []
    idx = 0
    for clean_seq, masked_seq in ((m1, m1_n), (m2, m2)):
        L = len(clean_seq)
        n_reads = max(4, int(round(15.0 * L / 10000)))
        for _ in range(n_reads):
            pos = int(rng.integers(0, L - 10000))
            s_clean = clean_seq[pos : pos + 10000]
            s_mask = masked_seq[pos : pos + 10000]
            flip = bool(rng.random() < 0.5)
            if flip:
                s_clean = _revcomp(s_clean)
                s_mask = _rc_iupac(s_mask)
            # Apply identical point substitutions to both copies so the ONLY difference is the N/IUPAC mask
            arr_c = list(s_clean)
            arr_m = list(s_mask)
            n_mut = max(1, int(round(len(arr_c) * 0.001)))
            for mp in rng.choice(len(arr_c), size=n_mut, replace=False):
                mp_i = int(mp)
                if arr_m[mp_i] in "ACGT":
                    opts = [b for b in "ACGT" if b != arr_c[mp_i]]
                    alt = str(rng.choice(opts))
                    arr_c[mp_i] = alt
                    arr_m[mp_i] = alt
            mat_clean_reads.append((f"m{idx}", "".join(arr_c), "I" * 10000))
            mat_n_reads.append((f"m{idx}", "".join(arr_m), "I" * 10000))
            idx += 1

    mat_n_rc = [(n, _rc_iupac(s), q[::-1]) for n, s, q in mat_n_reads]

    child_fq = tmp_path / "child.fq"
    pat_fq = tmp_path / "pat.fq"
    mat_clean_fq = tmp_path / "mat_clean.fq"
    mat_n_fq = tmp_path / "mat_n.fq"
    mat_n_rc_fq = tmp_path / "mat_n_rc.fq"
    _write_fq(child_fq, child_reads)
    _write_fq(pat_fq, pat_reads)
    _write_fq(mat_clean_fq, mat_clean_reads)
    _write_fq(mat_n_fq, mat_n_reads)
    _write_fq(mat_n_rc_fq, mat_n_rc)

    res_clean = assemble(
        child_fq, tmp_path / "clean.fa",
        paternal=pat_fq, maternal=mat_clean_fq,
        out_hap1=tmp_path / "clean_h1.fa", out_hap2=tmp_path / "clean_h2.fa",
        threads=4,
    )
    res_n = assemble(
        child_fq, tmp_path / "n.fa",
        paternal=pat_fq, maternal=mat_n_fq,
        out_hap1=tmp_path / "n_h1.fa", out_hap2=tmp_path / "n_h2.fa",
        threads=4,
    )
    res_n_rc = assemble(
        child_fq, tmp_path / "n_rc.fa",
        paternal=pat_fq, maternal=mat_n_rc_fq,
        out_hap1=tmp_path / "n_rc_h1.fa", out_hap2=tmp_path / "n_rc_h2.fa",
        threads=4,
    )

    clean_m = res_clean.stats["mat_hapmers"]
    n_m = res_n.stats["mat_hapmers"]
    assert n_m < clean_m, f"Expected N/IUPAC masking to strictly reduce mat_hapmers: clean={clean_m} vs n={n_m}"
    assert n_m == res_n_rc.stats["mat_hapmers"]
    for a, b in (("n.fa", "n_rc.fa"), ("n_h1.fa", "n_rc_h1.fa"), ("n_h2.fa", "n_rc_h2.fa")):
        assert hashlib.sha256((tmp_path / a).read_bytes()).hexdigest() == hashlib.sha256((tmp_path / b).read_bytes()).hexdigest()
    _assert_trio_pinned_z2_preserves_unpinned_edge_cut(tmp_path / "z2_pin_precision")
def _assert_trio_pinned_z2_preserves_unpinned_edge_cut(tmp_path):
    tmp_path.mkdir(parents=True, exist_ok=True)
    """Trio-pinned Z2 components must freeze confident pins rather than adding 1e16 penalties that erase small edge weights via binary64 ULP loss."""
    rng = np.random.default_rng(1707)
    bases = np.array(list("ACGT"))

    def rand_dna(n: int) -> str:
        return "".join(bases[rng.integers(0, 4, size=n)])

    def mutate_snps(seq: str, rate: float = 0.015) -> str:
        arr = list(seq)
        pos = rng.choice(len(arr), size=max(1, int(round(len(arr) * rate))), replace=False)
        alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
        for p in pos:
            arr[int(p)] = alts[arr[int(p)]][int(rng.integers(0, 3))]
        return "".join(arr)

    def embed_blocks(seq: str, blocks: list[str], start: int = 3000, step: int = 3000) -> str:
        arr = list(seq)
        for i, blk in enumerate(blocks):
            at = start + i * step
            arr[at:at + len(blk)] = list(blk)
        return "".join(arr)

    def sim_hifi(contigs: list[str], cov: int, prefix: str) -> list[tuple[str, str, str]]:
        out = []
        idx = 0
        for ci, seq in enumerate(contigs):
            L = len(seq)
            n_reads = max(30, (L * cov) // 9000)
            for _ in range(n_reads):
                rlen = min(L, int(rng.integers(8000, 10500)))
                st = int(rng.integers(0, max(1, L - rlen + 1)))
                s = seq[st:st + rlen]
                if rng.random() < 0.5:
                    s = _revcomp(s)
                out.append((f"{prefix}_{ci}_{idx}", s, "I" * len(s)))
                idx += 1
        return out

    # 8 strictly descending parental-informative anchor chromosomes (16 confident Trio pins at indices a=0..15
    # -> sc reaches 1.6e17 [1 ULP = 32.0, half-ULP = 16.0] under a 1e16 penalty before reaching shorter unpinned V1 at a=16!).
    # Maternal chr0 is +45 kb longer so length-balance tie-breaking favors V1 (44 kb) -> hap1,
    # directly opposing the real z2_adj collinear (23, 81)-minimizer edge weight (~8 doubletons < 16 half-ULP) pushing V1 -> hap2.
    pat_chrs, mat_chrs = [], []
    for k in range(8):
        base = rand_dna(76000 - k * 2500)
        p_seq = mutate_snps(base, 0.015)
        m_seq = mutate_snps(base, 0.015) + (rand_dna(45000) if k == 0 else "")
        pat_chrs.append(p_seq)
        mat_chrs.append(m_seq)

    # Link all 8 pairs into one connected z2_adj component via 2x400 bp shared blocks (~14 (23,81)-minimizers,
    # well below 8 kb reads so no overlap joins occur).
    for k in range(7):
        chain_b = [rand_dna(400) for _ in range(2)]
        pat_chrs[k] = embed_blocks(pat_chrs[k], chain_b, start=2000, step=3500)
        pat_chrs[k + 1] = embed_blocks(pat_chrs[k + 1], chain_b, start=10000, step=3500)
        pair_b = [rand_dna(400) for _ in range(2)]
        pat_chrs[k] = embed_blocks(pat_chrs[k], pair_b, start=20000, step=3500)
        mat_chrs[k] = embed_blocks(mat_chrs[k], pair_b, start=20000, step=3500)
    pair_last = [rand_dna(400) for _ in range(2)]
    pat_chrs[7] = embed_blocks(pat_chrs[7], pair_last, start=20000, step=3500)
    mat_chrs[7] = embed_blocks(mat_chrs[7], pair_last, start=20000, step=3500)

    # Shorter Mendelian 0/1 x 0/1 unpinned contig V1 (44 kb, present in BOTH parents -> t_llr == 0)
    # linked to pat_chrs[7] (a=15, hap1) via a 450 bp block (~8 collinear (23,81)-minimizer doubletons < 16 half-ULP at 1.6e17).
    v1_seq = rand_dna(44000)
    v1_link = [rand_dna(450)]
    pat_chrs[7] = embed_blocks(pat_chrs[7], v1_link, start=35000, step=2000)
    v1_seq = embed_blocks(v1_seq, v1_link, start=10000, step=2000)
    sig_v1 = v1_seq[30000:30060]

    child_reads = sim_hifi(pat_chrs + mat_chrs + [v1_seq], cov=16, prefix="c")
    # Identical V1 parental reads in both parents guarantee exact 0/1 x 0/1 (0 pat & 0 mat hap-mers on V1)!
    v1_par_reads = sim_hifi([v1_seq], cov=20, prefix="vpar")
    pat_reads = sim_hifi(pat_chrs, cov=16, prefix="p") + v1_par_reads
    mat_reads = sim_hifi(mat_chrs, cov=16, prefix="m") + [(f"m_{n}", s, q) for n, s, q in v1_par_reads]

    cfq, pfq, mfq = tmp_path / "c.fq", tmp_path / "p.fq", tmp_path / "m.fq"
    _write_fq(cfq, child_reads)
    _write_fq(pfq, pat_reads)
    _write_fq(mfq, mat_reads)

    h1_fa = tmp_path / "hap1.fa"
    h2_fa = tmp_path / "hap2.fa"
    assemble(cfq, tmp_path / "all.fa", paternal=pfq, maternal=mfq, out_hap1=h1_fa, out_hap2=h2_fa, threads=4)

    def has_sig(fa: Path, sig: str) -> bool:
        txt = "".join(ln.strip().upper() for ln in fa.read_text().splitlines() if not ln.startswith(">"))
        return sig in txt or _revcomp(sig) in txt

    assert has_sig(h2_fa, sig_v1) and not has_sig(h1_fa, sig_v1), "V1 (trans-linked to pat_chrs[7] on hap1) must land on hap2!"
