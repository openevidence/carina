# CARINA — Zero-Tuning Haplotype-Resolved De Novo Genome Assembler

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/carina/blob/main/paper/CARINA.pdf)

**v1.0.0** · One unified command assembles PacBio HiFi, Oxford Nanopore, Illumina paired-end, or mixed reads from 4-Mb bacteria to 3.1-Gb diploid human genomes — no technology flags, genome-size guesses, or manual ploidy switches.

https://github.com/user-attachments/assets/3f6a5c64-9938-45e0-8625-1082d69787e5

![CARINA v1.0 benchmarks. Whole human genome in 2.0 hours and 65 GiB versus 8.6 hours and 118 GiB for hifiasm, with fewer base, switch and structural errors but shorter haplotype contigs; Hi-C phasing without parents; nine data sets from bacteria to human; and null checks.](figures/fig_v100_benchmarks.png)

**CARINA** (**C**overage-**A**daptive **R**egime-**I**nvariant **N**on-parametric **A**ssembler) is a C++20/OpenMP haplotype-resolved *de novo* assembler with zero tuning knobs. It infers read accuracy, coverage, repeat multiplicity, and diploid phasing directly from the sequence data, with optional parental Trio, Hi-C, and ultra-long scaffolding inputs.

## Why CARINA

- **One command across every sequencing technology:** Auto-routes short-read Illumina paired-end, high-accuracy long reads (HiFi and R10.4.1 ONT), noisy ONT, and mixed hybrids with zero mode flags.
- **Full 3.1-Gb human diploid assembly in 2.0 hours and 65 GiB RAM:** Runs 4.3x faster than hifiasm 0.25.0 in 1.8x less memory with exact T2T reference QV 59.9 / 60.3 and 3.7x lower switch error.
- **Zero-parent Hi-C chromosome phasing:** Cuts chromosome 20 Hamming error from 26.3% (HiFi-only) to 0.215% at 2.32 GiB RAM on 16 CPUs (1.8x lower error and 7.4x less memory than hifiasm 0.25.0 + Hi-C at 0.385% and 17.25 GiB on 16 CPUs).
- **100% deterministic with five verified null classes:** Zero random number generators in the assembly path; zero false contigs across five random-DNA scales (10 kb to 5 Mb) and exact invariance across read shuffle, 100% reverse-complement, and role swaps.

## Installation

```bash
pip install carina-asm
```

CARINA compiles its native C++20/OpenMP binary cleanly during installation (supporting both OpenMP on Linux and OpenMP-free builds on macOS Apple Clang).

## Quick Start

```bash
# Single long-read FASTQ/FASTA file (HiFi, ONT, or mixed reads — auto-detected)
carina assemble --reads reads.fastq.gz --out assembly.fasta --threads 16

# Diploid primary and phased haplotypes (HiFi only, or add Hi-C / Trio / ultra-long reads)
carina assemble --reads hifi.fq.gz --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Trio-binned human diploid assembly from independent parental yak databases
carina assemble --reads hifi.fq.gz --hap1-yak pat.yak --hap2-yak mat.yak --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Hi-C phased diploid assembly with optional ultra-long reads
carina assemble --reads hifi.fq.gz --h1 hic_R1.fq.gz --h2 hic_R2.fq.gz --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Paired-end Illumina short reads
carina assemble --reads R1.fastq.gz --reads2 R2.fastq.gz --out assembly.fasta --threads 16
```

## Benchmarks

### 1. Human Diploid Benchmarks (HG002 chr20, chr1, and Full 3.1-Gb WGS)

| Dataset | Mode | Primary N50 | Haplotype NGA50 (H1 / H2) | Coverage (%) | Switch / Hamming (%) | Base Quality (QV) | Wall | Peak RAM |
|---|---|---|---|---|---|---|---|---|
| HG002 3.1-Gb WGS (32c) | Parental Trio | 89.95 Mb | 53.19 / 58.82 Mb | 99.28 | 0.08 / 0.11, 0.14 | 59.9 / 60.3 | 2.02 h | 64.9 GiB |
| HG002 3.1-Gb WGS (32c) | HiFi-only | 78.84 Mb | 57.87 Mb (dip) | 90.34 | 0.17, 0.15 / 20.3, 18.1 | 60.1 / 60.2 | 1.81 h | 66.2 GiB |
| HG002 chr1 (248 Mb, 16c) | Parental Trio | 131.09 Mb | 66.60 / 70.44 Mb | 99.99 | 0.14 / 0.09 | 60.9 | 18.5 min | 7.36 GiB |
| HG002 chr1 (248 Mb, 16c) | Real Arima Hi-C | 131.09 Mb | 70.34 / 70.44 Mb | 99.98 | 0.21 / 0.26 (0.62 chr) | 61.3 | 16.4 min | 6.76 GiB |
| HG002 chr20 (64 Mb, 16c) | Parental Trio | 38.54 Mb | 24.06 / 37.16 Mb | 99.88 | 0.13 / 0.08 | 57.8 | 6.8 min | 3.39 GiB |
| HG002 chr20 (64 Mb, 16c) | Real Arima Hi-C | 38.54 Mb | 25.85 Mb (dip) | 99.86 | 0.22 / 0.22 | 58.1 | 4.2 min | 2.32 GiB |
| HG002 chr20 (64 Mb, 16c) | HiFi-only | 38.55 Mb | 25.85 Mb (dip) | 99.86 | 0.29 / 26.3 | 58.3 | 4.1 min | 2.33 GiB |

On full 3.1-Gb HG002 Trio WGS (32 CPUs), CARINA runs 4.27x faster than hifiasm 0.25.0 (2.02 vs 8.62 h) in 1.82x less RAM (64.9 vs 118.0 GiB), with higher exact reference QV (59.9 / 60.3 vs 58.0 / 58.1), 3.66x lower switch error, and 3.1x fewer large structural errors per haplotype (18 vs 55; scored against the closer parent, CARINA HiFi-only had 48 vs 6 for CARINA Trio).

Hifiasm 0.25.0 holds longer per-haplotype NGA50 (61.8 / 69.5 Mb vs 53.2 / 58.8 Mb) and slightly lower haplotype 2 Hamming error (0.119% vs 0.142%).

Relative to v0.8.0's human table, WGS hap 2 Hamming moved from 0.082% (target-derived k-mers) to 0.142% (independent parental reads), and chr20 HiFi-only Hamming moved from 0.90% / 1.49% on 0.31-Mb unitigs to 26.3% on 25.85-Mb contigs (cut to 0.215% with Hi-C).

CARINA Trio runs use independent HG003/HG004 parental reads, whereas whole-genome hifiasm 0.25.0 used target-derived HG002 k-mers (which favor hifiasm on phasing). Whole-genome rows report exact T2T reference QV (read-based QV is 64.3 / 66.7 Trio and 65.0 / 66.1 HiFi-only); chr1 and chr20 rows report read-based yak QV.

Tables 2–3 and chr20 N50, QV, phasing, RAM, and wall time ran on the final v1.0.0 engine.

Chr1 rows and chr20 Hi-C alignment NGA50/coverage ran on the immediate pre-release engine before a small Hi-C junction-order refinement that can also change Hi-C-only output (chr20 unphased-join rows moved from 1,169 to 1,099 with unchanged N50, QV, and Hamming).

Full 3.1-Gb WGS ran on an earlier v1.0 pre-release engine before updates that also shortened *C. elegans* primary N50 from 6.17 to 5.01 Mb and *A. thaliana* from 23.19 to 22.14 Mb while improving base quality.

### 2. Bacterial, Fungal, Short-Read, and Hybrid Benchmarks (Same-Container Matched Threads vs v0.8.0)

| Dataset | Threads | Version | Contigs | N50 | NGA50 | Dup | Mis | yak QV | Wall (s) | RAM (GiB) |
|---|---|---|---|---|---|---|---|---|---|---|
| *K. pneumoniae* HiFi (v0.8.0) | 8t default | v0.8.0 | 15 (3 circ) | 5.41 Mb | 120 kb | 1.027 | 83 | 55.3 | 953 | 12.19 |
| *K. pneumoniae* HiFi (v1.0.0) | 8t default | **v1.0.0** | **3 (3 circ)** | **5.40 Mb** | 113 kb | **1.001** | **73** | **Inf** | **113** | **1.48** |
| *E. coli* CFT073 ONT (v0.8.0) | 8t default | v0.8.0 | 38 | 5.23 Mb | 1.37 Mb | 1.096 | 21 | 35.6 | 377 | 5.08 |
| *E. coli* CFT073 ONT (v1.0.0) | 8t default | **v1.0.0** | **18** | 4.27 Mb | **1.72 Mb** | **1.076** | **9** | **42.2** | **69** | **0.79** |
| *L. monocytogenes* ONT | 8t default | v0.8.0 / **v1.0.0** | 11 (1 circ) | 1.30 Mb | 1.61 Mb | 1.109 | 4 | 48.3 | 1344 | 8.90 |
| *V. cholerae* Illumina PE | 8t default | v0.8.0 / **v1.0.0** | 522 | 178 kb | 178 kb | 1.001 | 13 | 30.6 | 117 | 13.09 |
| *P. aeruginosa* Illumina PE | 8t default | v0.8.0 / **v1.0.0** | 206 | 321 kb | 98.4 kb | 1.003 | 67 | — | 117 | 10.31 |
| *E. coli* 25922 ONT | 8t default | v0.8.0 / **v1.0.0** | 153 (2 circ) | 1.70 Mb | 1.03 Mb | 1.644 | 35 | 27.9 | 1593 | 14.23 |
| *S. cerevisiae* ONT | 8t default | v0.8.0 / **v1.0.0** | 269 | 653 kb | 245 kb | 1.386 | 276 | 32.5 | 2435 | 13.22 |
| *V. cholerae* 675x ONT | 16t default | v0.8.0 / **v1.0.0** | 1314 (2 circ) | 43.2 kb | 550 kb | 2.059 | 118 | — | 1489 | 19.28 |
| *V. cholerae* 675x Hybrid | 16t default | v0.8.0 / **v1.0.0** | 1673 (5 circ) | 35.3 kb | 216 kb | 1.813 | 112 | 31.4 | 2335 | 24.62 |

On *E. coli* CFT073 R10.4.1 ONT, v1.0.0 also cut mismatches per 100 kb from 34.1 to 15.5 (2.2x fewer) and indels per 100 kb from 49.6 to 6.8 (7.3x fewer), raising alignment-broken NGA50 by 26% (1.37 to 1.72 Mb) while cutting misassemblies from 21 to 9.

### 3. Non-Human Eukaryotes and GC Extremes (Default CLI, Zero Manual Flags)

| Dataset | Accession / Note | Primary Contigs | Primary N50 | Genome Fraction (%) | Dup | NGA50 | yak QV | Wall (s) | RAM (GiB) |
|---|---|---|---|---|---|---|---|---|---|
| *A. thaliana* (4.98 Gb HiFi) | ERR17608907 | 135 (6 circ) | 22.14 Mb | 99.74 | — | 7.81 Mb | 38.1 | 1218 | 4.92 |
| *D. melanogaster* F1 diploid | SRR9969842 (Note 2) | 584 (3 circ) | 23.22 Mb | 93.20 | — | 5.45 Mb | 32.8 | 1357 | 5.88 |
| *C. elegans* | SRR26975047 | 43 | 5.01 Mb | 97.39 | — | 361 kb | 58.3 | 925 | 5.75 |
| *S. pombe* 30x HiFi | Note 1 | 13 (1 circ) | 4.73 Mb | 98.56 | 1.035 | 375 kb | 62.6 | 75 | 0.65 |
| *C. difficile* (28% GC HiFi) | Closed circle | 1 (1 circ) | 4.22 Mb | 91.54 | 1.001 | 149 kb | Inf | 73 | 1.25 |
| *P. aeruginosa* (67% GC HiFi) | High-GC | 13 | 6.71 Mb | 91.77 | 1.003 | 95.3 kb | Inf | 61 | 0.91 |
| Human HG00733 MHC (5 Mb) | 2 exact haps | 1 (2 all) | 4.95 Mb | 100.0 | — | 4.94 Mb | 57.7 | 31 | 0.36 |

*Note 1:* The *S. pombe* read set carries a published 2.228-Mb chromosome I strain inversion relative to the reference; Table 3 reports the 30x run (4.73 Mb primary N50, 375 kb NGA50, 13 primary contigs, 3.28 Mb `--out` N50 on 33 contigs, 75 s, 0.65 GiB, versus v0.8.0's 19 contigs, 2.26 Mb N50, 450 kb NGA50, 634 s, and 7.61 GiB), while Figure Panel C plots the 20x run (4.78 Mb primary N50, 14 primary contigs, QV 63.5, 35 s, 0.43 GiB).

*Note 2:* *A. thaliana*, *D. melanogaster* (all diploid contigs), *C. elegans*, and MHC NGA50/coverage use minimap2; *S. pombe*, *C. difficile*, and *P. aeruginosa* use QUAST.

## How CARINA Works

1. **Sequence-only regime detection:** CARINA reads raw sequences directly (never relying on FASTQ Phred headers) to estimate homopolymer-compressed error rate, coverage depth, and read-length regimes.

2. **Unified copy-flow diploid graph and polishing:** High-accuracy long reads run through disk-backed homopolymer-compressed error correction, haplotype-aware string-graph assembly, copy-number flow resolution, optional Trio/Hi-C/ultra-long phasing, and consensus polishing.

3. **Short-read and noisy-ONT paths:** Paired-end Illumina reads use an adaptive multi-k de Bruijn graph and gap closer; noisy ONT and short+long hybrids use coverage-saturated partial-order error correction and phased string-graph assembly.

## Null Controls and Determinism

- **Depth null:** 30x chromosome + 500x plasmid recovers both exact circular replicons with zero spurious contigs.
- **Read-order shuffle null:** Bit-exact identical assemblies under random read-order permutation across both HiFi diploid and real ONT inputs.
- **Deterministic core:** Zero random number generators in the assembly path; repeated runs are bit-for-bit identical.
- **Role-swap invariance:** Bit-exact identical assemblies under global 100% reverse complement, parental Trio database swap, Hi-C mate swap, and Illumina R1/R2 mate swap.
- **Structureless nulls:** Five random-DNA sizes (10 kb, 50 kb, 200 kb, 500 kb in-memory, and 5 Mb external-memory) emit zero contigs, and real chromosome 20 shuffled-mate Hi-C produces a bit-exact match to HiFi-only. In synthetic Hi-C null simulations, false links occur in 6 of 47,500 independent-mate trials (0.013%), 0 of 12,000 partial-signal trials, and 0 of 576 forced-unique trials.

## Known Limitations

- **Physical-strand tracking under per-read 50% reverse-complement:** Both the HiFi and ONT error-correction engines preserve per-read physical sequencing strand (`+` vs `-`) to filter strand-specific sequencing errors. Global 100% reverse-complement is bit-exact, whereas randomly reverse-complementing 50% of reads independently alters physical strand tags (0.04% length shift on *S. pombe* HiFi with unchanged 4.73 Mb N50; larger effect on noisy ONT).
- **Disk-backed engine accuracy scope and BAM/mixed inputs:** The external-memory, Trio, Hi-C, and ultra-long engine (`--external-mem`, `--hap1-yak`/`--hap2-yak`, `--h1`/`--h2`, `--ul`, or multi-file long reads) is validated for high-accuracy long reads (`<= 0.5%` homopolymer-compressed error rate) and exits cleanly with code 2 above that threshold. Unaligned BAM inputs run through the in-memory engine (pass FASTQ/FASTA for the disk-backed engine); passing `--primary` or `--unphased-joins` selects the disk-backed engine even on an unlabeled mixed HiFi+ONT file (pass ONT reads via `--ul` for diploid HiFi+ONT scaffolding).
- **Repeat-rich simulated genomes:** On extreme simulated tandem-repeat stress tests, rare seeds can close a shortened circular path; multi-copy resolution on ultra-noisy ONT remains an active focus for v1.1.
- **HG002 Trio haplotype NGA50 and hap 2 Hamming vs hifiasm:** CARINA leads hifiasm 0.25.0 on runtime (4.27x), RAM (1.82x), exact reference QV (+1.9 to +2.1), switch error (3.66x), and structural errors (3.1x), while hifiasm holds longer haplotype NGA50 (61.8 / 69.5 Mb vs 53.2 / 58.8 Mb) and slightly lower hap 2 Hamming error (0.119% vs 0.142%).

## Citation & License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `CITATION.cff` and `C3_CONSTANT_AUDIT.md` for citation metadata and the complete constant sensitivity audit.
