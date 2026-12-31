# CARINA

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

**Genome assembly with zero tuning knobs across PacBio HiFi, Oxford Nanopore, Illumina paired-end, hybrid, parental Trio, Hi-C, and polyploid genomes.**

CARINA (`carina-asm`) is a single C++20 and OpenMP assembler with a lightweight Python command-line interface. You give it your reads, and it infers seed spacing, error rates, coverage copy numbers, pore-strand consensus, ploidy, and haplotype phasing straight from the data. There are no technology flags, no manual thresholds, and no dataset-specific branches.

![CARINA v1.6.0 against v1.5.0. 14 of 19 paired runs are faster and all 19 give the same contigs: D. melanogaster by 47 s, human chromosome 20 from Oxford Nanopore reads by 25 s and C. elegans by 19 s; the slower ones lose at most 2.6 s. Memory falls in 10 pairs and rises in 9, by at most 0.23 GiB. The copy number was right in all 32 genomes tried, from one to six copies, and 92 of 95 simulated haplotypes were kept apart. With a second strain at 2 to 5x, false copies of the main strain fall by 81 to 97%, but most of the second strain is still missed. All controls and tests listed pass.](figures/fig_v160_benchmarks.png)

## Install

```bash
pip install carina-asm
```

Prebuilt wheels install on Linux (`x86_64`) and macOS (`arm64`), and the source archive compiles cleanly with any C++20 compiler and `zlib`.

## Quick Start

```bash
# Long-read (PacBio HiFi or Oxford Nanopore) haploid, diploid, or polyploid assembly
carina assemble --reads reads.fastq.gz --out assembly.fa.gz --haplotypes-dir haps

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

CARINA defaults to all available CPU cores, streams stage progress live to `stderr`, writes complete post-polish GFA 1.0 graphs carrying standard `LN:i:`, `rd:i:`, `KC:i:`, `dp:f:`, `cc:i:`, `hp:i:` tags and `A` read-tiling lines, and exports all inferred phased haplotypes (`hap1..hapP.fa`) when `--haplotypes-dir` is supplied.

## Why Use CARINA

- **Automatic haploid, diploid, and polyploid phasing.** CARINA infers sample ploidy directly from span-verified allelic homology and solves multi-state Potts belief propagation across triploid, tetraploid, and hexaploid genomes while reducing identically to diploid phasing when two haplotypes are present.
- **Production-ready workflows out of the box.** Native streaming BAM/uBAM and parallel BGZF ingestion work across primary reads, ultra-long ONT (`--ul`), and Hi-C (`--h1`/`--h2`). Persistent `--checkpoint-dir` snapshots resume after error correction and overlap discovery with identical outputs, and `.fa.gz` outputs compress natively on write.
- **Workstation-class human genome assembly.** Disk-backed `pread` read stores and fail-closed sharded overlap/polish spilling assemble a full 3.1-Gb human diploid Trio genome† in 43.2 GiB of peak memory (2.75× less than `hifiasm`'s 119.0 GiB on separate hardware), with 73.3 Mb primary N50, QV 67.1 / 70.6 by reads, and one confident structural flag across both haplotypes.
- **One engine across every sequencing technology.** PacBio HiFi, Oxford Nanopore, multi-lane Illumina paired-end, and unlabeled long-plus-short hybrids run through one unified pipeline. Per-read depth-capped thinning preserves rare plasmids beside deep chromosomes, and exact truncated-Poisson bubble survival cuts mis-phased major duplicates by 81% to 97% in ultra-shallow short-read mixtures.
- **Deterministic, strand-invariant, and fail-closed.** Running on 1, 4, or 8 threads produces identical contigs on both HiFi and Nanopore reads. Reversing half the reads, shuffling read order, or swapping parental labels leaves the assembly unchanged, pure-noise or shuffled Hi-C inputs produce zero false contigs or joins, and truncated or garbled FASTQ, FASTA, gzip, `.pbx`, or spill-storage reads stop loudly with a clear error (local disk and object-store FUSE scratch produce identical contigs).

## Headline Benchmarks

The figure above summarizes all 19 paired bacterial, eukaryotic, and human benchmarks alongside automatic haploid-to-hexaploid (`1n`–`6n`) phasing, ultra-shallow short-read duplicate reduction, and determinism/null controls. Representative assemblies:

| Dataset | Sequencing | Primary N50 | Base Quality (QV) | Peak RAM |
|---|---|---:|---:|---:|
| Human HG002 (chr20, Trio) | PacBio HiFi + parents | 36.53 Mb | 67.22 | 4.28 GiB |
| Human HG002 (chr20, Hi-C) | PacBio HiFi + Hi-C | 64.86 Mb | — | 2.24 GiB |
| Human HG002 (chr20, ONT) | Oxford Nanopore | 27.83 Mb | 25.26 | 6.97 GiB |
| *D. melanogaster* F1 | PacBio HiFi | 21.68 Mb | 55.33 | 7.52 GiB |
| *A. thaliana* | PacBio HiFi | 22.17 Mb | 58.31 | 4.73 GiB |
| *C. elegans* | PacBio HiFi | 11.29 Mb | 60.78 | 3.82 GiB |
| *S. pombe* (30x) | PacBio HiFi | 4.73 Mb | 79.04 | 1.14 GiB |
| *L. monocytogenes* | Oxford Nanopore | 2.94 Mb | 100.0 (Inf) | 2.83 GiB |
| *V. cholerae* (675x) | Oxford Nanopore | 3.03 Mb | 35.81 | 5.29 GiB |
| *P. aeruginosa* | Illumina paired-end | 321.3 kb | 44.91 | 1.81 GiB |

†Whole-genome 3.1-Gb human HG002 Trio metrics were measured on our pre-checkpoint core; warm-cache alternating ABAB chromosome-20 Trio runs faster (164.8 to 149.7 s) with identical haplotype N50 and switch/Hamming error rates.

## How It Works

CARINA packs input reads into a disk-backed two-bit store (memory-mapped below 4 GiB, streamed via `pread` above 4 GiB) and estimates sequencing error and coverage directly from the homopolymer-compressed k-mer spectrum. It corrects reads with a local haplotype-aware error model, builds an overlap graph without arbitrary fixed cutoffs, and solves integer copy numbers across repeats using a zero-allocation Dial-bucket minimum-cost network flow. It then infers ploidy and walks phased haploid, diploid, or polyploid paths via deterministic multi-state Potts belief propagation. Diploid (`2n`) paths are phased from read overlaps plus parental markers or Hi-C contacts when supplied, while `3n`–`6n` polyploid paths are phased from long-read overlaps. It polishes every contig with a continuous strand-aware consensus model up to 48-base homopolymers, and emits final FASTA (plain or `.fa.gz`) and GFA 1.0 graphs.

## Limitations

- On 3.1-Gb whole-genome human Trio, `hifiasm` retains longer haplotype-2 NGA50 (68.1 vs 60.7 Mb) while CARINA uses 2.75× less peak RAM (43.2 vs 119.0 GiB).
- Ultra-shallow short-read minor strains below majority survival (2×–5×) leave 81%–97% fewer mis-phased main-strain duplicates across all contigs (`718–941 kb` down to `0–2.5 kb` for `> 2 kb` alignments), though the remaining faint-strain reads fragment into more short contigs (e.g., `~1,190` vs `38` at 5×) and the faint strain itself remains mostly unrecovered; mixtures at `8×` and above are unchanged (`91.6%–99.2%` alignment coverage; `81%`/`92%`/`98%` unique variants at `8×`/`10×`/`15×`).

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
