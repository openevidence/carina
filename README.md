# CARINA

**Genome assembly with zero tuning knobs across PacBio HiFi, Oxford Nanopore, Illumina paired-end, hybrid, parental Trio, and Hi-C reads.**

CARINA (`carina-asm`) is a single C++20 and OpenMP assembler with a lightweight Python command-line interface. You give it your reads, and it infers seed spacing, error rates, coverage copy numbers, pore-strand consensus, and diploid phasing straight from the data. There are no technology flags, no manual thresholds, and no dataset-specific branches.

![CARINA benchmark overview across bacterial, eukaryotic, and whole human genome datasets](figures/fig_v140_benchmarks.png)

## Install

```bash
pip install carina-asm
```

Prebuilt wheels install on Linux (`x86_64`) and macOS (`arm64`), and the source archive compiles cleanly with any C++20 compiler and `zlib`.

## Quick Start

```bash
# Long-read (PacBio HiFi or Oxford Nanopore) haploid or diploid assembly
carina assemble --reads reads.fastq.gz --out assembly.fasta --threads 16

# Phased diploid assembly with parental k-mer tables (Trio) or Hi-C read pairs
carina assemble --reads reads.fastq.gz --out all.fa --primary pri.fa --hap1 hap1.fa --hap2 hap2.fa \
    --hap1-yak pat.yak --hap2-yak mat.yak --threads 32

carina assemble --reads reads.fastq.gz --out all.fa --primary pri.fa --hap1 hap1.fa --hap2 hap2.fa \
    --h1 hic_R1.fastq.gz --h2 hic_R2.fastq.gz --threads 32

# Pure Illumina paired-end or hybrid long-plus-short assembly
carina assemble --reads R1.fastq.gz --reads2 R2.fastq.gz --out short.fa --threads 16
carina assemble --reads long.fastq.gz,R1.fastq.gz,R2.fastq.gz --out hybrid.fa --threads 16

# Check expressed-gene completeness against a Panbiota .pbx single-cell atlas (NumPy only)
carina pbx-qc assembly.fasta atlas.pbx --transcripts transcripts.fa
```

`--out` writes the complete assembly, including both phased haplotypes and homozygous contigs. Pass `--primary`, `--hap1`, and `--hap2` when you also want deduplicated primary and per-haplotype FASTA files.

## Why Use CARINA

- **Workstation-class human genome assembly.** Large read stores stream directly from disk via `pread`, assembling a full 3.1-Gb human diploid Trio genome† in 43.2 GiB of peak memory (2.75× less than `hifiasm`'s 119.0 GiB on separate hardware), with 73.3 Mb primary N50, QV 67.1 / 70.6 by reads, and one confident structural flag across both haplotypes.
- **One engine across every sequencing technology.** PacBio HiFi, Oxford Nanopore, Illumina paired-end, and unlabeled long-plus-short hybrids run through one unified pipeline. Per-read depth-capped thinning keeps rare plasmids and minor co-sequenced species intact even beside 350× to 700× chromosomes.
- **Deterministic, strand-invariant, and fail-closed.** Running on 1, 4, or 8 threads produces the exact same contigs. Reversing half the reads, shuffling read order, or swapping parental labels leaves the assembly unchanged, pure-noise or shuffled Hi-C inputs produce zero false contigs or joins, and truncated or garbled FASTQ, FASTA, gzip, or `.pbx` files stop loudly with a clear error.
- **Built-in single-cell atlas QC.** CARINA reads Panbiota `.pbx` binary cell atlases with zero extra dependencies (`numpy` and Python's standard library only) so you can check expressed-gene completeness directly from the command line or Python API.

## Headline Benchmarks

The figure above shows full human whole-genome memory and accuracy, ultra-deep mixed-sample recovery, and all 20 paired bacterial, eukaryotic, and human benchmarks. Representative assemblies:

| Dataset | Sequencing | Primary N50 / NGA50 | Base Quality (QV) | Peak RAM |
|---|---|---:|---:|---:|
| Human HG002 (chr1, Trio)† | PacBio HiFi + parents | 142.4 Mb (hap 1 NGA50) | 63.55 | 6.47 GiB |
| Human HG002 (chr20, Hi-C) | PacBio HiFi + Hi-C | 64.86 Mb | — | 2.03 GiB |
| Human HG002 (chr20, ONT) | Oxford Nanopore | 27.83 Mb | 25.27 | 6.99 GiB |
| *D. melanogaster* F1 | PacBio HiFi | 21.68 Mb | 55.33 | 7.42 GiB |
| *A. thaliana* | PacBio HiFi | 22.17 Mb | 58.31 | 4.42 GiB |
| *C. elegans* | PacBio HiFi | 11.29 Mb | 60.78 | 3.60 GiB |
| *L. monocytogenes* | Oxford Nanopore | 2.95 Mb | Inf | 2.52 GiB |
| *V. cholerae* (675×) | Oxford Nanopore | 3.03 Mb | 35.81 | 5.32 GiB |
| *P. aeruginosa* | Illumina paired-end | 321.3 kb | 44.91 | 1.80 GiB |

†Measured on pre-final builds prior to the final deep-thinning, malformed-input, 2-strand polishing, and `.pbx` additions (the final release engine keeps chromosome-20 hap 1 identical while further lowering hap 2 phasing errors).

## How It Works

CARINA packs input reads into a disk-backed two-bit store (memory-mapped below 4 GiB, streamed via `pread` above 4 GiB) and estimates sequencing error and coverage directly from the homopolymer-compressed k-mer spectrum. It corrects reads with a local haplotype-aware error model, builds an overlap graph without arbitrary fixed cutoffs, and solves integer copy numbers across repeats using a minimum-cost network flow that is guaranteed to terminate. It then walks phased diploid paths using parental markers or Hi-C contacts when supplied, and polishes every contig with a continuous strand-aware consensus model covering homopolymers up to 48 bases.

## Limitations

- Widened homopolymer modeling (`kLongest = 48`) and per-read depth-capped thinning add 1% to 37% wall time on some paired benchmarks (while yeast Nanopore, *V. cholerae* Illumina PE, and single-flowcell human chr20 Nanopore run faster than before), trading runtime for higher Nanopore base quality, single-contig *L. monocytogenes* completion, improved human phasing, and rare-replicon recovery.
- Compared with an earlier 62.9 GiB whole-genome run, the 43.2 GiB human Trio assembly improves peak memory, switch rate, wrong-haplotype rate, and finished-genome QV, while primary N50 (90.0 to 73.3 Mb), haplotype-2 NGA50 (66.1 to 60.7 Mb), runtime (3.22 to 3.74 h), and all-MAPQ structural flags (11 to 15) moved back (`hifiasm` retains longer NGA50 at 59.9 / 68.1 Mb).

## Reproduce

```bash
python3 benchmarks/reproduce.py --quick                  # fast negative-control, invariance, and I/O checks (<60 s)
python3 benchmarks/reproduce.py --all --data-dir ./data  # download public open datasets and run CARINA + incumbents
```

## Documentation, History, & License

- **Version history and full per-release paired tables:** [CHANGELOG.md](CHANGELOG.md)
- **Complete inventory of fixed C++ constants:** [Fixed C++ constant inventory](C3_CONSTANT_AUDIT.md)
- **Citation:** See [CITATION.cff](CITATION.cff)
- **License:** MIT License (Copyright (c) 2026 Alexander Tarashansky, OpenEvidence)

## Citation

```bibtex
@software{tarashansky2026carina,
  author  = {Tarashansky, Alexander and {OpenEvidence}},
  title   = {CARINA: Zero-Tuning Haplotype-Resolved De Novo Genome Assembler},
  year    = {2026},
  url     = {https://github.com/openevidence/carina},
  note    = {Corresponding author: OpenEvidence}
}
```
