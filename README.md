# CARINA

**Genome assembly with zero tuning knobs across PacBio HiFi, Oxford Nanopore, Illumina paired-end, hybrid, parental Trio, and Hi-C reads.**

CARINA (`carina-asm`) is a single C++20 and OpenMP assembler with a lightweight Python command-line interface. You give it your reads, and it infers seed spacing, error rates, coverage copy numbers, pore-strand consensus, and diploid phasing straight from the data. There are no technology flags, no manual thresholds, and no dataset-specific branches.

![CARINA benchmark overview across bacterial, eukaryotic, and whole human genome datasets](figures/fig_v150_benchmarks.png)

## Install

```bash
pip install carina-asm
```

Prebuilt wheels install on Linux (`x86_64`) and macOS (`arm64`), and the source archive compiles cleanly with any C++20 compiler and `zlib`.

## Quick Start

```bash
# Long-read (PacBio HiFi or Oxford Nanopore) haploid or diploid assembly (plain or native .fa.gz output)
carina assemble --reads reads.fastq.gz --out assembly.fa.gz

# Phased diploid assembly with Hi-C (FASTQ.gz or native uBAM), post-polish GFA, Bandage noseq GFA, and resume checkpoints
carina assemble --reads hifi.ubam --ul ont_ul.ubam --h1 hic_R1.ubam --h2 hic_R2.ubam \
    --checkpoint-dir ckpt --out all.fa.gz --primary pri.fa.gz --hap1 hap1.fa.gz --hap2 hap2.fa.gz \
    --gfa all.gfa --gfa-noseq all.noseq.gfa --gfa-hap1 hap1.gfa --gfa-hap2 hap2.gfa

# Multi-lane Illumina paired-end or unlabeled hybrid long-plus-short assembly (process substitution supported)
carina assemble -1 L001_R1.fq.gz,L002_R1.fq.gz -2 L001_R2.fq.gz,L002_R2.fq.gz -o short.fa.gz
carina assemble -1 long.fastq.gz,R1.fastq.gz,R2.fastq.gz -o hybrid.fa.gz

# Check expressed-gene completeness against a Panbiota .pbx single-cell atlas (NumPy only)
carina pbx-qc assembly.fa.gz atlas.pbx --transcripts transcripts.fa
```

CARINA defaults to all available CPU cores, streams stage progress live to `stderr`, and writes complete post-polish, post-Hi-C GFA 1.0 graphs carrying standard `LN:i:`, `rd:i:`, `KC:i:`, `dp:f:`, `cc:i:`, `hp:i:` tags and `A` read-tiling lines.

## Why Use CARINA

- **Production-ready workflows out of the box.** Native streaming BAM/uBAM and parallel BGZF ingestion work across primary reads, ultra-long ONT (`--ul`), and Hi-C (`--h1`/`--h2`). Persistent `--checkpoint-dir` snapshots resume after error correction and overlap discovery with identical outputs, and `.fa.gz` outputs compress natively on write.
- **Workstation-class human genome assembly.** Disk-backed `pread` read stores and sharded overlap/polish spilling assemble a full 3.1-Gb human diploid Trio genome† in 43.2 GiB of peak memory (2.75× less than `hifiasm`'s 119.0 GiB on separate hardware), with 73.3 Mb primary N50, QV 67.1 / 70.6 by reads, and one confident structural flag across both haplotypes.
- **One engine across every sequencing technology.** PacBio HiFi, Oxford Nanopore, multi-lane Illumina paired-end, and unlabeled long-plus-short hybrids run through one unified pipeline. Per-read depth-capped thinning keeps rare plasmids and minor species intact beside 350× to 700× chromosomes.
- **Deterministic, strand-invariant, and fail-closed.** Running on 1, 4, or 8 threads produces identical contigs on both HiFi and Nanopore reads. Reversing half the reads, shuffling read order, or swapping parental labels leaves the assembly unchanged, pure-noise or shuffled Hi-C inputs produce zero false contigs or joins, and truncated or garbled FASTQ, FASTA, gzip, `.pbx`, or spill-storage reads stop loudly with a clear error (local disk and object-store FUSE scratch produce identical contigs).

## Headline Benchmarks

The figure above shows all 19 same-machine paired speed and memory comparisons across bacteria, eukaryotes, and human chromosome 20, whole-genome human memory, production workflow capabilities, and verification controls. Representative assemblies:

| Dataset | Sequencing | Primary N50 | Base Quality (QV) | Peak RAM |
|---|---|---:|---:|---:|
| Human HG002 (chr20, Trio) | PacBio HiFi + parents | 36.53 Mb | 67.22 | 4.27 GiB |
| Human HG002 (chr20, Hi-C) | PacBio HiFi + Hi-C | 64.86 Mb | — | 2.24 GiB |
| Human HG002 (chr20, ONT) | Oxford Nanopore | 27.83 Mb | 25.26 | 6.98 GiB |
| *D. melanogaster* F1 | PacBio HiFi | 21.68 Mb | 55.33 | 7.52 GiB |
| *A. thaliana* | PacBio HiFi | 22.17 Mb | 58.31 | 4.73 GiB |
| *C. elegans* | PacBio HiFi | 11.29 Mb | 60.78 | 3.83 GiB |
| *S. pombe* (30x) | PacBio HiFi | 4.73 Mb | 79.04 | 1.15 GiB |
| *L. monocytogenes* | Oxford Nanopore | 2.94 Mb | 100.0 (Inf) | 2.82 GiB |
| *V. cholerae* (675x) | Oxford Nanopore | 3.03 Mb | 35.81 | 5.20 GiB |
| *P. aeruginosa* | Illumina paired-end | 321.3 kb | 44.91 | 1.80 GiB |

†Whole-genome 3.1-Gb human HG002 Trio metrics were measured on our pre-checkpoint core; warm-cache paired chromosome-20 Trio runs 1.17× faster with identical haplotype N50 and switch/Hamming error rates.

## How It Works

CARINA packs input reads into a disk-backed two-bit store (memory-mapped below 4 GiB, streamed via `pread` above 4 GiB) and estimates sequencing error and coverage directly from the homopolymer-compressed k-mer spectrum. It corrects reads with a local haplotype-aware error model, builds an overlap graph without arbitrary fixed cutoffs, and solves integer copy numbers across repeats using a zero-allocation Dial-bucket minimum-cost network flow. It then walks phased diploid paths using flat open-addressed parental markers or Hi-C contacts when supplied, polishes every contig with a continuous strand-aware consensus model up to 48-base homopolymers, and emits final FASTA (plain or `.fa.gz`) and GFA 1.0 graphs.

## Limitations

- The flat open-addressed Trio k-mer table trades a temporary peak-memory increase during parental k-mer labeling (`+1.43 GiB` on chr20 Trio, released after string-graph phasing, before polishing) for 1.17× faster warm-cache Trio phasing (`205.1 -> 175.3 s`) and higher 30-core CPU utilization (`68.3% -> 79.1%`).
- On 3.1-Gb whole-genome human Trio, `hifiasm` retains longer haplotype-2 NGA50 (68.1 vs 60.7 Mb) while CARINA uses 2.75× less peak RAM (43.2 vs 119.0 GiB).

## Reproduce

```bash
python3 benchmarks/reproduce.py --quick                  # fast negative-control, invariance, and I/O checks (<60 s)
python3 benchmarks/reproduce.py --all --data-dir ./data  # download public open datasets and run CARINA + incumbents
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
- **Complete inventory of fixed C++ constants:** [Fixed C++ constant inventory](C3_CONSTANT_AUDIT.md)
- **Citation metadata:** [CITATION.cff](CITATION.cff)
- **License:** MIT License (Copyright (c) 2026 Alexander Tarashansky, OpenEvidence)
