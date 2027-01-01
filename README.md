# CARINA

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

**Genome assembly with zero tuning knobs across PacBio HiFi, Oxford Nanopore, Illumina paired-end, hybrid, parental Trio, Hi-C, and polyploid genomes.**

CARINA (`carina-asm`) is a single C++20 and OpenMP assembler with a lightweight Python command-line interface. You give it your reads, and it infers seed spacing, error rates, coverage copy numbers, pore-strand consensus, ploidy, and haplotype phasing straight from the data. There are no technology flags, no manual thresholds, and no dataset-specific branches.

![CARINA v1.6.1 benchmark summary across paired bacterial, eukaryotic, and human datasets, automatic haploid-to-hexaploid phasing, ultra-shallow short-read duplicate reduction, and invariance controls.](figures/fig_v160_benchmarks.png)

*Figure: paired 1.6-series benchmark plate (`v1.6.1` produces bit-identical assembly contigs across all 10 headline datasets below and passes 155 package tests; Panel A bacterial/yeast QVs reflect earlier development subsamples, whereas the table below reports live `v1.6.1` Open-20 default `--out` QVs and freshly measured 30-vCPU peak RAM.)*

## Install

```bash
pip install carina-asm
```

Prebuilt wheels install on Linux (`x86_64`, `aarch64`) and macOS 15+ (`arm64`, `x86_64`); on earlier macOS or other POSIX systems, the source archive compiles with a C++20 compiler and `zlib` (POSIX APIs only; Windows is not supported).

## Quick Start

```bash
# Long-read (PacBio HiFi or Oxford Nanopore) haploid, diploid, or polyploid assembly
# Pass --primary to write deduplicated primary contigs alongside --out (all contigs)
carina assemble --reads reads.fastq.gz --out all.fa.gz --primary primary.fa.gz --haplotypes-dir haps

# Phased diploid assembly with Hi-C (FASTQ.gz or native uBAM), post-polish GFA, noseq GFA, and resume checkpoints
carina assemble --reads hifi.ubam --ul ont_ul.ubam --h1 hic_R1.ubam --h2 hic_R2.ubam \
    --checkpoint-dir ckpt --out all.fa.gz --primary pri.fa.gz --hap1 hap1.fa.gz --hap2 hap2.fa.gz \
    --gfa all.gfa --gfa-noseq all.noseq.gfa --gfa-hap1 hap1.gfa --gfa-hap2 hap2.gfa

# Multi-lane Illumina paired-end or unlabeled hybrid long-plus-short assembly (process substitution supported)
carina assemble -1 L001_R1.fq.gz,L002_R1.fq.gz -2 L001_R2.fq.gz,L002_R2.fq.gz -o short.fa.gz
carina assemble -1 long.fastq.gz,R1.fastq.gz,R2.fastq.gz -o hybrid.fa.gz

# Check expressed-gene completeness against a Panbiota .pbx single-cell atlas (NumPy only)
carina pbx-qc primary.fa.gz atlas.pbx --transcripts transcripts.fa
```

CARINA defaults to all available CPU cores, streams stage progress live to `stderr`, writes post-polish GFA 1.0 contig graphs (plain or `.gfa.gz`) with `LN:i:`, `rd:i:`, `KC:i:`, `dp:f:`, `cc:i:`, and `hp:i:` tags plus DNA-space `A` read-tiling lines, streams FASTA to stdout on `-o -` or `-o /dev/stdout`, and exports inferred phased haplotypes (`hap1..hapP.fa[.gz]`) when `--haplotypes-dir` is supplied.

## Why Use CARINA

- **Automatic haploid, diploid, and polyploid phasing.** CARINA infers sample ploidy directly from span-verified allelic homology and solves multi-state Potts belief propagation across triploid, tetraploid, and hexaploid genomes while reducing identically to diploid phasing when two haplotypes are present.
- **Production workflows out of the box.** Native streaming BAM/uBAM and parallel BGZF ingestion work across primary reads, ultra-long ONT (`--ul`), and Hi-C (`--h1`/`--h2`). Persistent `--checkpoint-dir` snapshots resume after error correction and overlap discovery with identical outputs, and `.fa.gz` outputs compress natively on write.
- **Low-memory whole-genome human assembly.** Disk-backed `pread` read stores and fail-closed sharded overlap/polish spilling assembled a full 3.1-Gb human HG002 diploid Trio genome† in 43.2 GiB of peak RAM (3.74 h on 32 CPUs, versus 119.0 GiB for `hifiasm` on separate hardware; see Limitations and Trade-Offs for full NGA50, QV, and Hamming details).
- **One engine across every sequencing technology.** PacBio HiFi, Oxford Nanopore, multi-lane Illumina paired-end, and unlabeled long-plus-short hybrids run through one unified pipeline, with per-read depth-capped thinning above 224× to preserve rare plasmids beside deep chromosomes and truncated-Poisson bubble survival to cut false major duplicates in shallow short-read mixtures.
- **Deterministic, strand-invariant, and fail-closed.** Running on 1, 4, or 8 threads produces identical contigs on both HiFi and Nanopore reads. Reversing half the reads, shuffling read order, or swapping parental labels leaves the assembly unchanged, pure-noise or shuffled Hi-C inputs produce zero false contigs, and truncated FASTQ, FASTA, gzip, `.pbx`, or spill-storage reads stop with a non-zero exit code.

## Headline Benchmarks

The figure above summarizes 19 paired bacterial, eukaryotic, and human benchmarks alongside `1n`–`6n` polyploid phasing, shallow short-read duplicate reduction, and invariance controls. Representative assemblies on live `v1.6.1` (eukaryote and human rows use `--primary`; bacterial and yeast rows use default `--out`):

| Dataset | Sequencing | Output | N50 | Base Quality (QV) | Peak RAM |
|---|---|---|---:|---:|---:|
| Human HG002 (chr20, Trio) | PacBio HiFi + parents | `--primary` | 36.53 Mb | 67.22 | 4.28 GiB |
| Human HG002 (chr20, Hi-C) | PacBio HiFi + Hi-C | `--primary` | 64.86 Mb | — | 2.23 GiB |
| Human HG002 (chr20, ONT) | Oxford Nanopore | `--primary` | 27.83 Mb | 25.26 | 7.01 GiB |
| *D. melanogaster* F1 | PacBio HiFi | `--primary` | 21.68 Mb | 55.33 | 7.52 GiB |
| *A. thaliana* | PacBio HiFi | `--primary` | 22.17 Mb | 58.31 | 4.71 GiB |
| *C. elegans* | PacBio HiFi | `--primary` | 11.29 Mb | 60.78 | 3.83 GiB |
| *S. pombe* (30×, `SRR34654306`) | PacBio HiFi | `--out` | 4.73 Mb | 64.99 | 1.14 GiB |
| *L. monocytogenes* (`SRR26899103`) | Oxford Nanopore | `--out` | 2.94 Mb | 57.94 | 2.81 GiB |
| *V. cholerae* (`SRR26899144`) | Oxford Nanopore | `--out` | 3.03 Mb | 36.16 | 5.31 GiB |
| *P. aeruginosa* | Illumina paired-end | `--out` | 321.3 kb | 44.91 | 1.81 GiB |

†Full 3.1-Gb human HG002 Trio metrics were measured on a pre-final `v1.4.0` build (43.2 GiB peak RAM, 3.74 h on 32 CPUs; `hifiasm` 119.0 GiB on separate hardware); full 3.1-Gb Trio has not yet been re-timed on `v1.6.1`.

## How It Works

CARINA packs input reads into a disk-backed two-bit store (memory-mapped below 4 GiB, streamed via `pread` above 4 GiB) and estimates sequencing error and coverage directly from the homopolymer-compressed k-mer spectrum. It corrects reads with a local haplotype-aware error model, builds an overlap graph without arbitrary fixed cutoffs, and solves integer copy numbers across repeats using a zero-allocation Dial-bucket minimum-cost network flow. It infers ploidy and walks phased haploid, diploid, or polyploid paths via deterministic multi-state Potts belief propagation (`2n` using read overlaps plus parental markers or Hi-C when supplied; `3n`–`6n` from long-read overlaps), polishes contigs with a continuous strand-aware model up to 48-base homopolymers, and emits FASTA (plain or `.fa.gz`) and GFA 1.0 outputs.

## Limitations and Trade-Offs

- **3.1-Gb human HG002 Trio WGS (pre-final `v1.4.0` vs `hifiasm` on separate hardware):** CARINA cut peak RAM 2.75× (43.2 vs 119.0 GiB, 3.74 h) and had lower switch error (0.075% / 0.047% vs 0.285% / 0.182%), while `hifiasm` led both haplotypes in T2T-HG002v1.1 aligned NGA50 (59.9 / 68.1 vs 59.3 / 60.7 Mb) and Hamming error (0.217% / 0.137% vs 0.272% / 0.156%). Read-based `yak qv -f 0` was 67.1 / 70.6 while T2T-HG002v1.1 raw 31-mer QV was 61.6 / 61.8; structural evaluation showed 1 `MAPQ >= 30` flag and 15 all-MAPQ flags.
- **Default `--out` vs `--primary` and bacterial/yeast edge cases:** On heterozygous eukaryotes, pass `--primary` for deduplicated primary contigs (default `--out` emits all haplotype contigs with lower N50). On `SRR34654306` *S. pombe*, default `--out` reaches 4.73 Mb N50 at 30×–100× but drops to 3.28 Mb at 15× and 20×. On `SRR26899103` *L. monocytogenes* ONT, live `v1.6.1` default `--out` emits 3 contigs at QV 57.94 (regressed from earlier 74.84).
- **GFA 1.0 scope, routing boundaries, and shallow mixtures:** GFA 1.0 outputs support native `.gfa.gz` compression, DNA-space `A` read-tiling lines carrying original input read names, and per-contig depth tags on both long-read and short-read assemblies; `L` lines currently emit circular self-links only (no inter-contig overlap links). Two internal boundaries remain: reads under 605 bp route to the short-read multi-k engine, and per-read depth-capped thinning activates above 224×. In 2×–5× short-read mixtures, extra main-strain copies drop 81%–97% while faint-strain reads fragment into more short contigs and remain mostly unrecovered (8× and above are unchanged).

## Reproduce

```bash
python3 benchmarks/reproduce_public.py                   # cross-platform CLI, polyploid, PE, nulls, checkpoints, and .pbx (<30 s)
python3 benchmarks/reproduce.py --quick                  # negative-control, invariance, and fail-closed I/O checks (<60 s)
python3 benchmarks/reproduce.py --all --data-dir ./data  # download public open ENA datasets and run CARINA + installed incumbents
```

## Citation & License

```bibtex
@software{carina2026,
  author = {Tarashansky, Alexander and {OpenEvidence}},
  title = {CARINA: Universal Zero-Tuning-Knob Genome Assembler},
  year = {2026},
  url = {https://github.com/openevidence/carina},
  note = {Corresponding author: OpenEvidence}
}
```

- **Version history and full per-release paired tables:** [CHANGELOG.md](CHANGELOG.md)
- **Complete inventory of fixed C++ constants:** [CONSTANT_INVENTORY.md](CONSTANT_INVENTORY.md)
- **Third-party algorithm and format notices:** [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)
- **Citation metadata:** [CITATION.cff](CITATION.cff)
- **License:** MIT License (Copyright (c) 2026 Alexander Tarashansky, OpenEvidence)
