# CARINA

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

**Genome assembly with zero tuning knobs across PacBio HiFi, Oxford Nanopore, Illumina paired-end, hybrid, parental Trio, Hi-C, and polyploid genomes.**

CARINA (`carina-asm`) is a single C++20 and OpenMP assembler with a lightweight Python command-line interface. You give it your reads, and it infers seed spacing, error rates, coverage copy numbers, pore-strand consensus, ploidy, and haplotype phasing straight from the data. There are no technology flags, no manual thresholds, and no dataset-specific branches.

![CARINA v1.7.0 benchmarks: a whole human genome against earlier CARINA and hifiasm, 19 read sets against v1.6.0, old PacBio reads and repeat runs, and software checks.](figures/fig_v170_benchmarks.png)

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

The figure and the tables are measured on `v1.7.0`.

**Whole human genome.** HG002 from PacBio HiFi reads alone (48×, no parents, no Hi-C), scored with `dipcall` against the GIAB v5.0q truth set. Both assemblers had the same reads and the same type of machine (90 CPUs).

| | CARINA `v1.7.0` | hifiasm 0.25.0 |
|---|---:|---:|
| Small-variant errors, autosomes | **48,849** | 96,361 |
| Of these, where both haplotypes are assembled | **20,513** | 66,370 |
| False / missed structural variants | **233** / **5,153** | 245 / 5,299 |
| Autosomal sequence on neither haplotype | 3.39 Mb | **2.35 Mb** |
| N50 of haplotype 1 / haplotype 2 | 72.8 / 70.3 Mb | **79.9** / **84.3 Mb** |
| Primary contigs | 667 | **189** |
| Time | **2.8 h** | 4.1 h |
| Peak RAM | **79.7 GiB** | 124.0 GiB |

**Other genomes** (`--primary`, Illumina: `--out`). Base quality is what `yak qv` finds against the reads, before its correction.

| Dataset | Sequencing | N50 | Base quality (QV) | Peak RAM |
|---|---|---:|---:|---:|
| Human HG002 (chr20, Trio) | PacBio HiFi + parents | 64.07 Mb | 66.0 | 4.30 GiB |
| Human HG002 (chr20, Hi-C) | PacBio HiFi + Hi-C | 64.86 Mb | — | 2.25 GiB |
| Human HG002 (chr20) | Oxford Nanopore | 30.37 Mb | — | 8.91 GiB |
| *D. melanogaster* F1 | PacBio HiFi | 21.61 Mb | 52.8 | 7.47 GiB |
| *A. thaliana* | PacBio HiFi | 22.17 Mb | 58.0 | 4.73 GiB |
| *C. elegans* | PacBio HiFi | 6.21 Mb | 60.4 | 3.84 GiB |
| *S. pombe* (30×) | PacBio HiFi | 4.73 Mb | no error seen | 1.15 GiB |
| *L. monocytogenes* | Oxford Nanopore | 2.94 Mb | no error seen | 2.81 GiB |
| *V. cholerae* | Oxford Nanopore | 3.03 Mb | 40.0 | 4.21 GiB |
| *P. aeruginosa* | Illumina paired-end | 321.3 kb | 43.1 | 1.81 GiB |

†Measured on an earlier build (43.2 GiB peak RAM, 3.74 h on 32 CPUs; `hifiasm` 119.0 GiB on separate hardware). Assembly of a whole human genome with parents has not been measured again since.

## How It Works

CARINA packs input reads into a disk-backed two-bit store (memory-mapped below 4 GiB, streamed via `pread` above 4 GiB) and estimates sequencing error and coverage directly from the homopolymer-compressed k-mer spectrum. It corrects reads with a local haplotype-aware error model, builds an overlap graph without arbitrary fixed cutoffs, and solves integer copy numbers across repeats using a zero-allocation Dial-bucket minimum-cost network flow. It infers ploidy and walks phased haploid, diploid, or polyploid paths via deterministic multi-state Potts belief propagation (`2n` using read overlaps plus parental markers or Hi-C when supplied; `3n`–`6n` from long-read overlaps), polishes contigs with a continuous strand-aware model up to 48-base homopolymers, and emits FASTA (plain or `.fa.gz`) and GFA 1.0 outputs.

## Limitations and Trade-Offs

- **3.1-Gb human HG002 Trio WGS (an earlier build vs `hifiasm` on separate hardware):** CARINA cut peak RAM 2.75× (43.2 vs 119.0 GiB, 3.74 h) and had lower switch error (0.075% / 0.047% vs 0.285% / 0.182%), while `hifiasm` led both haplotypes in T2T-HG002v1.1 aligned NGA50 (59.9 / 68.1 vs 59.3 / 60.7 Mb) and Hamming error (0.217% / 0.137% vs 0.272% / 0.156%). Read-based `yak qv -f 0` was 67.1 / 70.6 while T2T-HG002v1.1 raw 31-mer QV was 61.6 / 61.8; structural evaluation showed 1 `MAPQ >= 30` flag and 15 all-MAPQ flags.
- **Small changes of the reads can change the contigs.** *C. elegans* has an N50 of 6.2 Mb in the table. In two runs with 1 in 5,000 reads left out it was 10.4 and 11.3 Mb. `v1.6.0` had 10.2 to 11.3 Mb in four runs and 6.2 Mb in a fifth. The base quality of *S. cerevisiae* from nanopore reads was 50 to 56 in eight such runs, and 50 to 56 with `v1.6.0` too.
- **A contig that nothing ties to a haplotype can land on the wrong one.** Where parents or Hi-C are missing, this leaves one haplotype without its copy. One contig of 1.8 Mb on human chromosome 2 is the main reason for the 3.39 Mb in the table. A build from just before, which differs mainly in how reads are aligned at inversions, put it on the other side, and had 2.08 Mb.
- **Haplotype 1 of the whole human genome is in shorter pieces than with the earlier `1.4.0` build.** Its N50 is 72.8 Mb instead of 83.8 Mb (while primary contigs drop from 707 to 667).
- **Base quality can be lower than in `v1.6.0`.** *A. thaliana* falls from 58.3 to 58.0, because of one new join that the reference confirms but a single read supports.
- **DNA from something else at low coverage stays in the output.** The *V. cholerae* nanopore sample holds about 9 Mb of other DNA, read 3 to 5 times. How much of it is kept changes with small changes of the reads. The run in the table gives 20 contigs, two others with 1 in 5,000 reads left out gave 119 and 346. `v1.6.0` gave 9 to 36. The more is kept, the lower are N50 and QV of the whole output.
- **A small plasmid with two forms may stay open.** The 2-micron plasmid of *S. cerevisiae* occurs in two forms, and a few molecules hold one of each. From nanopore reads both forms came out as circles in 3 of 8 runs, which left out different 1 in 5,000 reads, and in 8 of 8 with `v1.6.0`. In two others one circle holds both forms, and in three they are linear contigs that can join the two forms.
- **Nanopore reads can take more time and memory than in `v1.6.0`.** Human chromosome 20 takes 726 s instead of 700 s and 8.9 GiB instead of 7.0.
- **Old PacBio reads (continuous long reads) take about 1.65 times as long as with Flye** on the two bacterial genomes tried.
- **`--out` holds the contigs of all haplotypes.** For one copy of a heterozygous genome, use `--primary`.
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
