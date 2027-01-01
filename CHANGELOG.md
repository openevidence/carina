# Changelog

All notable changes to CARINA. Numbers come from the verified paired benchmarks of each release.

## [1.7.0] - 2027-01-01

### Added
- **Assemblies from old PacBio reads (continuous long reads, about 15% errors).** *S. aureus* `SRR27467539` gave no contig in 30 minutes before (`v1.4.0`, 8 CPUs; a build made soon after `v1.6.0` closed it in 44 minutes); it is now one circular chromosome, in one of two runs base for base the one that Flye gives and in the other 2 bases shorter. `DRR170693` is one complete circle in five of five runs.
- **Coverage that falls from the origin of replication to the terminus.** Where cells grow fast there is up to three times as much DNA near the origin. The number of copies is now judged against the coverage at the place, if a gradient explains it better than sudden steps do. None is found in the human, fly, cress and yeast genomes tried.
- **Alleles that no parent, contact or read ties together** go to opposite haplotypes if they share more words in the same order than lie between with another partner.

### Changed
- **Reads that lose whole stretches.** What is lost goes on with a probability of its own, learned from the reads. On human chromosome 20 (HG002, PacBio HiFi 48x, two runs each) wrong indels in tandem repeats fall from about 250 to 105 and all errors from about 1,165 to 1,004.
- **Reads are aligned in tandem repeats at the price the alignment itself has for a gap.** False structural insertions fall; polishing nanopore reads takes about 2 GiB more on human chromosome 20.

### Fixed
- Reads on either side of an inversion were aligned from end to end, straight across it, and noisy reads were then cut or became a mixture of both versions. In a simulation with 19% errors this spoilt 10 of 24 reads, and now 1.
- A seed is never so short that it is met elsewhere by chance, and a read is only compared with reads from its own place.

### Whole human genome (HG002, PacBio HiFi 48x alone, 90 CPUs, GIAB v5.0q)

| | v1.4.0 | v1.7.0 | hifiasm 0.25.0 |
|---|---:|---:|---:|
| Small-variant errors, autosomes | 66,493 | 48,849 | 96,361 |
| Of these, where both haplotypes are assembled | 31,603 | 20,513 | 66,370 |
| False / missed structural variants | 846 / 5,614 | 233 / 5,153 | 245 / 5,299 |
| Autosomal sequence on neither haplotype | 6.77 Mb | 3.39 Mb | 2.35 Mb |
| N50 of haplotype 1 / haplotype 2 | 83.8 / 70.3 Mb | 72.8 / 70.3 Mb | 79.9 / 84.3 Mb |
| Time | 13,639 s | 10,130 s | 14,677 s |
| Peak RAM | 71.1 GiB | 79.7 GiB | 124.0 GiB |

### Paired with `v1.6.0`, in one container each, 30 CPUs

Each cell: `v1.6.0` -> `v1.7.0`. Primary contigs; QV is `yak qv` before its correction.

| Dataset | N50 (Mb) | Contigs | QV | Time (s) | Peak RAM (GiB) |
|---|---:|---:|---:|---:|---:|
| *C. elegans* HiFi | 11.29 -> 6.21 | 46 -> 54 | 60.8 -> 60.4 | 292 -> 280 | 3.84 -> 3.84 |
| *A. thaliana* HiFi | 22.17 -> 22.17 | 92 -> 91 | 58.3 -> 58.0 | 378 -> 407 | 4.73 -> 4.73 |
| *D. melanogaster* F1 HiFi | 21.68 -> 21.61 | 399 -> 376 | 53.5 -> 52.8 | 556 -> 508 | 7.52 -> 7.47 |
| *S. pombe* 20x HiFi | 4.73 -> 4.73 | 19 -> 24 | no error -> no error | 16 -> 18 | 1.01 -> 1.03 |
| *S. pombe* 30x HiFi | 4.73 -> 4.73 | 21 -> 22 | no error -> no error | 20 -> 25 | 1.16 -> 1.15 |
| *L. monocytogenes* ONT | 2.94 -> 2.94 | 1 -> 1 | no error -> no error | 187 -> 177 | 2.82 -> 2.81 |
| *E. coli* 25922 ONT | 5.13 -> 5.13 | 6 -> 5 | no error -> no error | 174 -> 191 | 2.74 -> 2.76 |
| *S. cerevisiae* ONT | 0.80 -> 0.80 | 25 -> 32 | 54.5 -> 49.6 | 211 -> 218 | 1.77 -> 1.87 |
| *V. cholerae* ONT | 3.03 -> 3.03 | 9 -> 20 | 47.9 -> 40.0 | 402 -> 414 | 5.15 -> 4.21 |
| *V. cholerae* hybrid | 3.03 -> 3.03 | 9 -> 20 | 44.9 -> 43.1 | 406 -> 423 | 5.39 -> 4.36 |
| *C. difficile* HiFi | 4.22 -> 4.22 | 2 -> 2 | no error -> no error | 26 -> 31 | 1.63 -> 1.64 |
| *K. pneumoniae* HiFi | 5.40 -> 5.40 | 3 -> 3 | no error -> no error | 47 -> 48 | 1.16 -> 1.18 |
| *P. aeruginosa* HiFi | 6.71 -> 6.71 | 5 -> 5 | no error -> no error | 30 -> 31 | 1.31 -> 1.29 |
| Human HG00733 MHC HiFi | 4.98 -> 4.98 | 1 -> 1 | 71.5 -> 74.9 | 16 -> 17 | 0.69 -> 0.68 |
| *V. cholerae* Illumina | 0.18 -> 0.18 | 421 -> 421 | 33.9 -> 33.9 | 75 -> 74 | 2.29 -> 2.29 |
| *P. aeruginosa* Illumina | 0.32 -> 0.32 | 102 -> 102 | 43.1 -> 43.1 | 95 -> 94 | 1.80 -> 1.81 |
| Human chr20 trio | 36.53 -> 64.07 | 16 -> 13 | 66.2 -> 66.0 | 170 -> 168 | 4.28 -> 4.30 |
| Human chr20 Hi-C | 64.86 -> 64.86 | 16 -> 14 | — -> — | 145 -> 144 | 2.22 -> 2.25 |
| Human chr20 ONT | 27.83 -> 30.37 | 198 -> 194 | — -> — | 700 -> 726 | 6.99 -> 8.91 |

With 1 in 5,000 reads left out the results vary: *C. elegans* N50 10.4 and 11.3 Mb; *V. cholerae* ONT 119 and 346 contigs, as more or less foreign DNA at 3 to 5x is kept (`v1.6.0`: 9 to 36); *D. melanogaster* N50 15.9 Mb and 452 contigs (`v1.6.0`: also 15.9 Mb in one of three runs); *S. cerevisiae* QV 49.6 to 55.9, and both forms of its 2-micron plasmid as circles in 3 of 8 runs (`v1.6.0`: 8 of 8).

## [1.6.1] - 2026-12-31

### Fixed
- **GFA 1.0 DNA-space `A` read-tiling coordinates, input read names, & per-contig short-read depth (`read_sources.hpp`, `gfa_io.hpp`, `carina_short_multik.hpp`, `main.cpp`):** Maps post-polish `A` read-tiling coordinates back onto exact polished DNA bases (linear, flipped, and circular contigs), preserves original FASTQ/FASTA/BAM read IDs with zero extra RAM when GFA is not requested, and computes per-contig `dp:f:`/`rd:i:`/`KC:i:` coverage on short-read GFAs (zero assembly FASTA drift vs `v1.6.0`).
- **Native `.gfa.gz` compression, `-o -` / `-o /dev/stdout` streaming, & uppercase `.FA.GZ` (`gfa_io.hpp`, `carina_short_multik.hpp`, `main.cpp`, `assembler.py`, `cli.py`):** Compresses `.gfa.gz` outputs with RFC-1952 `zlib` across long-read, short-read, haplotype, and empty-input modes; streams assembled FASTA cleanly to `stdout` on `-o -` and `-o /dev/stdout` (sending CLI JSON to `stderr` in stdout-FASTA mode without creating a literal `./-` file); handles case-insensitive `.FA.GZ` in `--haplotypes-dir`.
- **Upfront fail-closed validation & Python API hardening (`assembler.py`, `cli.py`, `gpu_bethe.py`, `pbx_qc.py`, `main.cpp`):** Rejects output file flags pointing to existing directories, missing/corrupt `--hap1-yak`/`--hap2-yak` (`YAK\2` magic), 0-byte `.gz` read files, non-IUPAC characters in FASTQ/FASTA sequences, and `-t`/`threads <= 0` upfront with `rc=2` / `ValueError`; fixes `carina_core --help` (`rc=0`); validates finite symmetric `J` in `gpu_bethe.py` and finite `[0, 1]` `min_kmer_frac` in `pbx_qc.py`; fixes `--primary` CLI help text and includes `inferred_ploidy`, `haplotypes_dir`, `haplotype_paths`, and `checkpoint_dir` in CLI JSON stdout.
- **Multi-architecture stripped wheels & real wheel CI smoke test (`.github/workflows/publish.yml`, `setup.py`, `pyproject.toml`, `MANIFEST.in`):** Adds Linux `aarch64` and macOS `x86_64` wheels alongside Linux `x86_64` and macOS `arm64`, strips `carina_core` in wheels, excludes C++ source trees from binary wheels while keeping full `src/carina/cpp/` in sdist, adds macOS `libomp` rpath + OpenMP-missing build warning, bumps Python classifiers through `3.14`, and runs real `carina --version`, `-t 2` assembly, and `pytest` inside `CIBW_TEST_COMMAND`.

## [1.6.0] - 2026-12-30

### Added
- **Automatic polyploid phased assembly (`3n` / `4n` / `6n`, `P = 1..16`):** Single-pass span-verified (`>= 50%` shorter contig) continuous length-fraction allelic clique ploidy inference (`inferred_ploidy` in `stats.json`), deterministic damped log-space `P`-state Potts belief propagation (`run_deterministic_potts_bp`, reducing identically to `Z2` Ising for `P <= 2`), dosage-aware K-way haplotype assignment (`1n`, `2:2`, `3:1`, `P*n` homozygous blocks; verified `32/32` exact ploidy inference across 30 simulated + 2 real genomes and `92/95` simulated haplotypes `>= 95%` complete, with 3 haplotypes missing part of a shared block retained in `all.fa`), `--haplotypes-dir <dir>` (`hap1..hapP.fa[.gz]`), and per-haplotype GFA `hp:i:1..P` tags (`tests/test_polyploid_phasing.py`). Parental markers and the global Hi-C phasing step choose between two haplotypes and apply to diploid (`2n`) assemblies; `3n` and above are phased from long-read overlaps.
- **Exact truncated-Poisson majority-survival law for short-read strain mixtures (`carina_short_multik.hpp`):** Inverts `E[Pois(lambda) | X >= k_cut] > mu_50(k_cut)` directly from `is_error_bubble_minor()` (zero magic constants), cutting total extra main-strain sequence across all contigs by `81%–97%` at ultra-shallow `2x`/`3x`/`5x` depths (`762 -> 22 kb`, `847 -> 45 kb`, `945 -> 175 kb` means of 3 mixtures; `718–941 kb -> 0–2.5 kb` counting only `> 2 kb` matches, with short fragmented contigs rising from `26–41` to `169–1,187` and the faint strain still mostly unrecovered), while leaving all 6 mixtures at `8x..50x` unchanged (`91.6%–99.2%` alignment coverage across 3 seeds; `81%`/`92%`/`98%` unique variants at `8x`/`10x`/`15x`) alongside real *V. cholerae* / *P. aeruginosa* paired-end assemblies (`test_ultra_shallow_second_strain_no_misphased_duplicates`).
- **One set of haplotypes in every output (`main.cpp`, `assembler.py`):** `--haplotypes-dir`, `--hap1`/`--hap2` and `--gfa-hap1`/`--gfa-hap2` hold the same haplotypes of a diploid or polyploid genome whichever of them are asked for, diploid Hi-C phasing included. The directory is cleared of `hap<number>.fa[.gz]` files of an earlier run, one that cannot be written ends the run with exit code 2 even where there are no contigs, and `inferred_ploidy` is then `0`.

### Performance
- Four bit-exact algorithmic/SIMD optimizations across `ReadChoice` (exact `changes()` resync, direct 2-bit `observe_packed_2bit`, 16-entry prefetch ring, 3-bit register-blocked L3 Bloom), `ReadSupport` (AVX2 4-lane direct 2-bit SplitMix64), `ReadConsensus` (`256 KiB` `circ_bloom`), and `CopyFlow::prices()` (OpenMP parallel pricing):
  - *D. melanogaster* F1 HiFi: `601.4 -> 554.0 s` (`-47.4 s`, `7.519 GiB`, bit-exact `QV 55.332`).
  - Human HG002 chr20 ONT (same-container paired): `713.3 -> 688.2 s` (`-25.1 s`, `7.094 -> 6.973 GiB`, `-124 MiB` (`-0.121 GiB`) RAM, bit-exact `27.83 Mb` primary N50 & `QV 25.26`).
  - *C. elegans* HiFi: `310.8 -> 292.0 s` (`-18.8 s`, `3.823 GiB`, bit-exact `QV 60.776`).
  - Human HG002 chr20 Real-Parent Trio (warm-cache alternating `ABAB`: `v1.5.0 -> v1.6.0 -> v1.5.0 -> v1.6.0` = `178.0 / 146.0 / 151.6 / 153.4 s`, mean `164.8 -> 149.7 s`, `-15.1 s`, bit-exact `h1/h2` N50 & `W/H`).

## v1.5.0 (2026-12-29)

### Added
- **Post-Polish, Post-Hi-C GFA 1.0, Standard Ecosystem Tags, Bandage `--gfa-noseq`, Per-Haplotype GFA, & `A` Read-Tiling Lines (`gfa_io.hpp`, `main.cpp`, `assembler.py`, `cli.py`):** Emits `--gfa` strictly after Stage D polishing and Stage E Hi-C phasing so every GFA `S` segment matches the polished FASTA with zero base/homopolymer diffs and carries `LN:i:`, `rd:i:`, `KC:i:`, `dp:f:`, `cc:i:`, and `hp:i:` tags plus `A` read-tiling lines; adds `--gfa-noseq`, `--gfa-hap1`, and `--gfa-hap2`.
- **Native Streaming BAM/uBAM & Parallel BGZF for `--ul` and `--h1`/`--h2` (`ul_hic_hooks.hpp`, `main.cpp`):** Unifies UL and Hi-C ingestion on `carina::v10::ReadFile`, removing BAM rejection and single-threaded `gzopen`.
- **Deterministic Stage B + Stage C Checkpoint / Resume (`checkpoint.hpp`, `main.cpp`, `assembler.py`, `cli.py`):** `--checkpoint-dir` persists input-fingerprint-verified Stage B (`ec_state.bin` + `.2bit` stores) and Stage C (`ovl_state.bin`), skipping EC and OVL on resume with identical FASTA parity. Both stages are keyed on the reads and on the parental inputs (which files, and which parent), 64-bit digests cover the state files and every `.2bit` store, and a checkpoint that is stale, truncated or altered is rebuilt. Ultra-deep libraries that were thinned resume as well. Input from a pipe turns checkpointing off with a notice, as does thinning with one parent only.
- **Unbounded Affinity-Aware Default Threads & Live `stderr` Streaming (`assembler.py`, `cli.py`, `main.cpp`):** Removes the silent 16-core cap (defaults to full `os.sched_getaffinity(0)` / `omp_get_max_threads()`) and streams stage progress line-by-line via `Popen` (`--quiet` optional).
- **Native `.fa.gz` Output, Zero-Re-Read Stats, Multi-Lane Illumina PE, & One-Shot FIFO / `<(...)` Support (`gfa_io.hpp`, `carina_short_multik.hpp`, `main.cpp`, `assembler.py`):** Writes RFC-1952 gzipped FASTA natively when output ends in `.gz`, reads summary stats straight from `stats.json`, accepts comma-separated multi-lane R1/R2 lists with and without long reads (in a hybrid run the `--reads2` files are the mates of the last `--reads` files, lane by lane, and unequal read counts are an error), and spools one-shot pipes/FIFOs for every input flag, into `--tmp-dir` where it is given.
- **Exact `part_of_chromosome()` Loop Bar, Zero-Malloc Intrusive-List Dial `O(m)` CopyFlow, Flat Open-Addressed `TrioYakFilter`, & RAII 64/32-Shard Spills (`string_graph.hpp`, `copy_flow.hpp`, `carina_ext_store.hpp`, `ovl_graph.hpp`, `polish.hpp`, `origin.hpp`):** Fixes double-counted `closed` fallback in `part_of_chromosome()` (lifting *S. pombe* 30x `all.fa` N50 `3.28 -> 4.73 Mb`, `+44.1%`), cuts warm-cache HG002 chr20 Trio runtime `1.17x` (`205.1 -> 175.3 s` ABBA mean, lifting 30-core CPU efficiency `68.3% -> 79.1%`), cuts *D. melanogaster* F1 runtime `657.9 -> 591.6 s` at `7.52 GiB` and exact `QV 55.332`, cuts *C. elegans* `333.6 -> 275.9 s`, cuts *A. thaliana* `355.8 -> 344.6 s` (`-11.1 s`), cuts *V. cholerae* ONT wall (`317.1 -> 306.9 s`, `-10.3 s`) and RAM (`5.335 -> 5.202 GiB`, `-136 MiB`), and cuts paired HG002 chr20 ONT (`818.16 -> 811.01 s`, `6.926 -> 6.975 GiB`).

- **Every Requested Output, or Exit Code 2 (`main.cpp`, `carina_short_multik.hpp`):** Short-read runs, hybrid runs in which the short reads win, and runs with nothing to assemble write every FASTA (`.fa.gz` as gzip), `--gfa`, `--gfa-noseq`, `--gfa-hap1` and `--gfa-hap2` that was asked for. A file that cannot be written, and any exception, ends the core with an `[ERROR]` line and exit code 2, and its temporary files are removed.
- **FUSE/NFS-Safe RAII Spill Cleanup & Fail-Closed Shard Reads (`ovl_graph.hpp`, `polish.hpp`):** Keeps named spill shards alive until release/close instead of unlinking open file descriptors and throws on any shard seek/read failure, eliminating silent shard loss on object-store FUSE mounts (verified identical 4/4 FASTA output between local SSD and GCSFUSE scratch on HG002 chr20 Trio; **v1.4.0 users running with `--tmp-dir` on object-store FUSE mounts should upgrade**, as `v1.4.0`'s unlinked spill descriptors could silently lose shards and emit wrong contigs without exiting non-zero). Run lengths learned from vote shards on disk (inputs of 32 GiB or more) now equal those learned in memory.

### Full Paired Benchmarks (`v1.4.0` vs `v1.5.0`, Same-Container 30-vCPU: 17 Pairs `c3d-standard-60` 60-GiB Cap; chr20 ONT `c3d-standard-30` 60-GiB Cap; chr20 Trio `c3d-standard-30` 110 GiB)

| Dataset | v1.5.0 N50 | v1.5.0 Ctgs | v1.5.0 QV (adj) | v1.4.0 -> v1.5.0 Wall (s) | v1.4.0 -> v1.5.0 RAM (GiB) |
|---|---:|---:|---:|---:|---:|
| *C. elegans* HiFi | 11.286 Mb | 46 | 60.78 | 333.55 -> 275.87 | 3.626 -> 3.829 |
| *A. thaliana* HiFi | 22.174 Mb | 92 | 58.31 | 355.78 -> 344.64 | 4.410 -> 4.728 |
| *D. melanogaster* F1 HiFi | 21.676 Mb | 399 | 55.33 | 657.89 -> 591.61 | 7.425 -> 7.524 |
| *S. pombe* 20x HiFi | 4.727 Mb | 19 | 76.42 | 12.18 -> 14.00 | 1.014 -> 0.992 |
| *S. pombe* 30x HiFi | 4.727 Mb | 21 | 79.04 | 22.64 -> 22.49 | 1.102 -> 1.146 |
| *L. monocytogenes* ONT | 2.945 Mb | 1 | 100.0 (Inf) | 157.03 -> 153.23 | 2.516 -> 2.821 |
| *E. coli* 25922 ONT | 5.132 Mb | 6 | 64.11 | 175.13 -> 172.37 | 2.457 -> 2.731 |
| *S. cerevisiae* ONT | 0.801 Mb | 25 | 54.54 | 177.78 -> 177.50 | 1.523 -> 1.774 |
| *V. cholerae* 675x ONT | 3.028 Mb | 9 | 35.81 | 317.13 -> 306.86 | 5.335 -> 5.202 |
| *V. cholerae* 675x Hybrid | 3.028 Mb | 9 | 31.89 | 367.66 -> 372.30 | 5.565 -> 5.480 |
| *C. difficile* HiFi | 4.220 Mb | 2 | 100.0 (Inf) | 25.69 -> 25.33 | 1.369 -> 1.631 |
| *K. pneumoniae* HiFi | 5.402 Mb | 3 | 100.0 (Inf) | 36.47 -> 37.37 | 1.011 -> 1.155 |
| *P. aeruginosa* HiFi | 6.711 Mb | 5 | 100.0 (Inf) | 23.14 -> 22.90 | 1.018 -> 1.300 |
| Human HG00733 MHC | 4.980 Mb | 1 | 49.43 | 12.96 -> 12.88 | 0.668 -> 0.672 |
| *V. cholerae* Illumina PE | 177.713 kb | 421 | 32.97 | 72.61 -> 73.41 | 2.296 -> 2.294 |
| *P. aeruginosa* Illumina PE | 321.262 kb | 102 | 44.91 | 93.68 -> 93.87 | 1.819 -> 1.799 |
| Human HG002 chr20 Trio (30t, warm ABBA mean) | 36.532 Mb | — | 67.22 | 205.13 -> 175.31 | 2.844 -> 4.271 |
| Human HG002 chr20 Real Hi-C (100%) | 64.862 Mb | — | — | 163.85 -> 148.96 | 2.032 -> 2.244 |
| Human HG002 chr20 ONT (1fc, warm pair) | 27.827 Mb | 198 | 25.26 | 818.16 -> 811.01 | 6.926 -> 6.975 |

## v1.4.0 (2026-12-29)

### Added
- **Large-Store `>= 4 GiB` `pread` Streaming & Scaled `ReadChoice` Tiling (`carina_ext_store.hpp`, `common.hpp`, `read_choice.hpp`):** Automatically streams `.2bit` stores above 4 GiB via thread-safe `pread` + `posix_fadvise(POSIX_FADV_DONTNEED)` with zero-overhead `mmap` fast paths and a 24-byte POD `RunQuality` below 4 GiB, plus `16 GiB` `read_choice` tiling and L3-first dynamic Bloom scaling (`8 MiB` up to `1 GiB`). Cuts full 3.1-Gb HG002 Real-Parent Trio WGS peak RAM to **43.23 GiB** (`2.75x` below `hifiasm 0.25.0`'s `118.99 GiB` on separate hardware and `1.45x` below pre-v1.2.0 CARINA's `62.86 GiB`, measured on pre-final build `c062b6d5`, pre-final build prior to the final deep-thinning, malformed-input, 2-strand `update_mol_llr`, and `.pbx` additions).
- **Per-Read Depth-Capped Poisson Thinning (`hap_ec.hpp`, `kmer_spectrum.hpp`):** Replaces uniform `192x` thinning with strand-symmetric `p(r) = min(1, 192 / min(q75(r), modal_cov))` gated on `modal_cov > 224` and `solid_q75_cov > 224`, lifting shallow plasmid & rare-species recovery in `350x–700x` mixed-depth samples from `0%` (5 of 8 lost) to `89.6%–100.0%` (all 8 recovered) while cutting *V. cholerae* 675x ONT/hybrid contigs `12 -> 9` and lifting exhaustive `-f 0` QV (`31.82 -> 35.81` ONT, `30.26 -> 31.89` hybrid).
- **Zero-Dependency Panbiota `.pbx` Atlas Ingestion & QC (`src/carina/_pbx.py`, `src/carina/pbx_qc.py`, `src/carina/cli.py`):** Pure `numpy` + stdlib PBX1 v1 reader with local + HTTP(S) Range support, strict header/directory/block CRC-32 checks, RFC-1951 `1,032:1` pre-allocation deflate-bomb guard, duplicate `gene/id` rejection, and `carina pbx-qc` / `carina assemble --pbx-qc` CLI & Python API (`0` new mandatory dependencies).
- **Continuous `kLongest = 48` Homopolymer Polishing & AVX2/Zero-Alloc Kernels (`shown_versions.hpp`, `alignment.hpp`, `edit_band.hpp`, `polish.hpp`):** Eliminates the `L = 7..10` homopolymer support gap (lifting *L. monocytogenes* ONT from `2` contigs / `QV 74.84` to `1` single chromosome with `0` base errors, improving *D. melanogaster* and *S. cerevisiae* ONT QV, and improving all 4 `chr20` Hi-C and `chr1` Trio phasing error rates).
- **Canonical Zero-Magic-Bound Two-Strain Illumina PE & Fail-Closed Sequence I/O (`carina_short_multik.hpp`, `read_files.hpp`, `carina_ext_store.hpp`):** Single-copy Kirchhoff locus filter + 3-way Poisson Bayes test + PE-span linkage test cures single-isolate false strain duplication (`4.14 Mb` on *V. cholerae* PE, `449 -> 421` contigs; `119 -> 102` contigs on *P. aeruginosa* PE) while recovering `99.6–99.9%` of minor strains with `0` misassemblies; truncated or misframed plain and gzipped FASTQ/FASTA inputs fail closed cleanly across all entry points.

### Full Paired Benchmarks (`v1.3.0` vs `v1.4.0`, Same-Machine 30-vCPU `c3d-standard-60`)

| Dataset | v1.4.0 N50 | v1.4.0 Ctgs | v1.4.0 QV (adj) | v1.3.0 -> v1.4.0 Wall (s) | v1.3.0 -> v1.4.0 RAM (GiB) |
|---|---:|---:|---:|---:|---:|
| *C. elegans* HiFi | 11.286 Mb | 46 | 60.78 | 324.72 -> 325.74 | 3.542 -> 3.599 |
| *A. thaliana* HiFi | 22.174 Mb | 92 | 58.31 | 342.70 -> 356.06 | 4.423 -> 4.416 |
| *D. melanogaster* F1 HiFi | 21.676 Mb | 399 | 55.33 | 705.05 -> 785.07 | 7.484 -> 7.424 |
| *S. pombe* 20x HiFi | 4.727 Mb | 19 | 76.42 | 12.40 -> 12.86 | 1.017 -> 1.009 |
| *S. pombe* 30x HiFi | 4.727 Mb | 21 | 79.04 | 21.36 -> 23.27 | 1.106 -> 1.102 |
| *L. monocytogenes* ONT | 2.945 Mb | 1 | Inf | 178.28 -> 185.74 | 2.484 -> 2.524 |
| *E. coli* 25922 ONT | 5.132 Mb | 6 | 64.11 | 198.45 -> 201.27 | 2.460 -> 2.451 |
| *S. cerevisiae* ONT | 0.801 Mb | 25 | 54.54 | 195.31 -> 176.43 | 1.530 -> 1.519 |
| *V. cholerae* 675x ONT | 3.028 Mb | 9 | 35.80 | 315.07 -> 430.44 | 4.301 -> 5.319 |
| *V. cholerae* 675x Hybrid | 3.028 Mb | 9 | 31.89 | 262.04 -> 340.78 | 4.386 -> 5.543 |
| *C. difficile* HiFi | 4.220 Mb | 2 | Inf | 30.25 -> 31.31 | 1.365 -> 1.364 |
| *K. pneumoniae* HiFi | 5.402 Mb | 3 | Inf | 38.34 -> 40.90 | 1.045 -> 1.006 |
| *P. aeruginosa* HiFi | 6.711 Mb | 5 | Inf | 26.01 -> 29.47 | 1.021 -> 1.022 |
| Human HG00733 MHC | 4.980 Mb | 1 | 49.43 | 13.18 -> 15.65 | 0.675 -> 0.671 |
| *V. cholerae* Illumina PE | 177.713 kb | 421 | 32.97 | 76.08 -> 73.67 | 2.291 -> 2.299 |
| *P. aeruginosa* Illumina PE | 321.262 kb | 102 | 44.91 | 91.40 -> 94.84 | 1.815 -> 1.801 |
| Human HG002 chr20 Trio (warm-matched) | 36.532 Mb | — | 67.22 | 160.33 -> 181.73 | 2.840 -> 2.827 |
| Human HG002 chr20 Real Hi-C (100%) | 64.862 Mb | — | — | 155.38 -> 156.36 | 2.054 -> 2.032 |
| Human HG002 chr20 ONT (1-fc, paired) | 27.827 Mb | 198 | 25.27 (T2T) | 713.80 -> 705.65 | 6.755 -> 6.986 |
| Human HG002 chr1 Trio† (32 CPUs) | 142.433 Mb (hap 1 NGA50) | — | 63.55 | 649.24 -> 708.81 | 6.337 -> 6.472 |

## v1.3.0 (2026-12-28)

### Added
- **Parallel Gzip / FASTA / FASTQ / BAM Reader (`gz_reader.hpp`, `read_files.hpp`, `tests/test_v10_gz_reader.cpp`):** Multi-threaded portable C++20 + zlib reader (`441/441` zlib-exact test cases) with asynchronous read-while-packing in `carina_ext_store.hpp` and parallel short-read loading in `carina_short_multik.hpp`.
- **Canonical 192x Poisson Thinning & Continuous Poisson EC Learning (`hap_ec.hpp`, `kmer_spectrum.hpp`):** Strand-symmetric `50%`-RC-invariant thinning guarded on both `modal_cov` and `solid_q25_cov`, paired with continuous raw-spectrum initial-error Poisson read sampling (`base_learn` scaling inversely with `init_eps`).
- **Monotone Lyapunov `CopyFlowModel` Termination (`copy_flow.hpp`):** Exact profile-cost monotone stopping in `stand_still()` and `refine()` plus `one_scale()` guard in `at_one_depth()`, guaranteeing finite convergence and curing the 2-cycle stall on high-depth chromosomes beside 1x foreign ONT contamination (100x 1.5 Mb chromosome + 1x 6 Mb foreign ONT yields an exact 1,500,000 bp circular chromosome with 0 base errors plus 121 kb in 2 small foreign contigs, finishing in 18.26 s at 1.56 GiB on 30 threads and 303 s on 2 threads vs v1.2.0 not finishing within 1,500 s), backed by permanent unit test `test_high_depth_chromosome_beside_1x_fragmented_junk_terminates`.
- **Multi-Core `CopyFlow`, Exact `SiteLaw` Upper Bounds, AVX2 `ReadChoice`, Zero-Alloc OVL Pass-1, & 8-Byte Wavefront Myers (`copy_flow.hpp`, `site_law.hpp`, `read_choice.hpp`, `ovl_graph.hpp`, `edit_band.hpp`, `edit_distance.hpp`, `read_consensus.hpp`, `shown_versions.hpp`):** Largest-first `schedule(dynamic, 1)` + dirty-component skip in `WalkSolver::solve`, 1–2 GiB bounded `ReadChoice` streaming tiles with bit-exact AVX2/scalar SplitMix64, zero-allocation OVL Pass-1 containment precheck, 256-run spatial `nearest_place_dist` prefilter, frozen-EM `shown_versions.hpp` (`1t == 4t == 8t` bit-exact), and `length_places.hpp` empty-gap early exit with `last_bases_` repeat-finder caching.
- **1x-Anchored 0-Mismatch Illumina PE Super-Read Merger & Multi-Scale DAG Gap Closer (`carina_short_multik.hpp`):** Cuts *V. cholerae* PE contigs 34% (`682 -> 449`), lifts QV `+2.48` (`30.46 -> 32.94`), and cuts PE RAM 29%–38% (`2.30 / 1.82 GiB`), while preserving minor-strain recovery (`0.9949` at 30x beside 170x).

### Fixed
- **Missing-Overlap Conflict Guard (`string_graph.hpp`):** Preserves strong parental/read conflict `|lcis| > join_bar` at missing-overlap crossings and restricts centered Hi-C tie-breaking to pairs where both continuations exist.
- **Unsampled-Strand Fallback & Weighted E-Step LOO (`origin.hpp`, `shown_versions.hpp`):** Treated absent strands in `origin::allelic_shares` as unsampled strictly when `stride > 1 && 0 < count < stride`, and matched weighted E-step LOO subtraction in `VersionLaw::learn()`.

### Performance & Quality Highlights (Paired `c3d-standard-30` vs `v1.2.0`)
- *V. cholerae* 675x ONT: **1633.3 s -> 317.0 s** (5.15x faster), RAM **8.61 -> 4.34 GiB**.
- Human HG002 chr20 1-flowcell ONT (3.51 Gb, unpaired unphased ONT-only; exceeded 3,600 s in earlier v1.2.0 profiling): **754.7 s** at **7.02 GiB** (`pri/h1 NG50 34.09 / 33.41 Mb`, `h2 N50 12.46 Mb`, `0` false joins (100 kb rule), `99.46%` complete).
- *S. cerevisiae* ONT: **383.9 s -> 232.1 s** (1.65x faster), RAM **3.46 -> 1.55 GiB** (2.23x less RAM).
- *D. melanogaster* F1 HiFi: **1175.9 s -> 672.4 s** (1.75x faster), N50 **20.87 -> 21.68 Mb**.
- Human HG002 chr20 Trio: **412.3 s -> 200.2 s** (2.06x faster); chr20 Real Hi-C (matched 30-vCPU): **213.8 s -> 161.9 s** (1.32x faster, `2.09 -> 2.06 GiB`, all 4 `W/H` improved); chr1 Real-Parent Trio (250 Mb, separate 32-CPU containers; 1.13x vs earlier pre-v1.2.0 build's 848.8 s): **1092.5 s -> 754.1 s** (1.45x faster, 0 paternal structural flags, QV **63.55**).

### Paired Benchmarks & Honest Tradeoffs vs v1.2.0

Rows in the first two tables and chr20 Trio/Hi-C are matched same-hardware paired runs (`c3d-standard-30`, 30 vCPUs, 60 GiB hard memory cap) comparing live v1.2.0 against v1.3.0; chr1 Trio ran on separate 32-CPU cloud containers (an earlier pre-v1.2.0 build ran in 848.8 s, against which the speedup is 1.13x), and human chr20 ONT is an unpaired benchmark row. Base quality is exhaustive whole-file `yak qv -p -f 0` (adjusted QV), except chr1 and chr20 Trio (which skip contigs under 100 kb) and human chr20 ONT (which reports T2T 31-mer QV).

### Long-Read & Hybrid Benchmarks

| Dataset | v1.3.0 Primary N50 | v1.3.0 Contigs | v1.3.0 QV (adj) | v1.3.0 Wall (s) | v1.3.0 RAM (GiB) | v1.2.0 Wall (s) / RAM (GiB) |
|---|---:|---:|---:|---:|---:|---:|
| C. elegans HiFi | 11.286 Mb | 46 | 60.89 | 316.63 | 3.560 | 422.68 / 3.800 |
| A. thaliana HiFi | 22.174 Mb | 92 | 58.31 | 444.90 | 4.432 | 616.07 / 4.497 |
| D. melanogaster F1 HiFi | 21.676 Mb | 399 | 55.34 | 672.38 | 7.482 | 1175.91 / 6.411 |
| S. pombe 20x HiFi | 4.727 Mb | 19 | 76.42 | 13.61 | 1.036 | 15.63 / 0.814 |
| S. pombe 30x HiFi | 4.727 Mb | 21 | 79.04 | 21.35 | 1.130 | 24.54 / 1.148 |
| L. monocytogenes ONT | 2.945 Mb | 2 | 74.84 | 207.67 | 2.493 | 347.28 / 3.315 |
| E. coli 25922 ONT | 5.132 Mb | 6 | 64.11 | 222.64 | 2.465 | 273.02 / 3.289 |
| S. cerevisiae ONT | 0.801 Mb | 25 | 54.45 | 232.09 | 1.553 | 383.86 / 3.459 |
| V. cholerae 675x ONT | 3.028 Mb | 12 | 31.82 | 317.01 | 4.343 | 1633.33 / 8.607 |
| V. cholerae 675x Hybrid | 3.028 Mb | 12 | 30.25 | 312.77 | 4.601 | 1624.81 / 8.801 |
| C. difficile 28% GC HiFi | 4.220 Mb | 2 | Inf | 31.46 | 1.368 | 37.54 / 1.399 |
| K. pneumoniae HiFi | 5.402 Mb | 3 | Inf | 44.67 | 1.019 | 52.53 / 0.959 |
| P. aeruginosa 67% GC HiFi | 6.711 Mb | 5 | Inf | 27.61 | 1.040 | 31.31 / 1.033 |
| Human HG00733 MHC (5 Mb) | 4.980 Mb | 1 | 49.48 | 13.85 | 0.690 | 15.31 / 0.453 |

### Pure Illumina Paired-End Benchmarks

| Dataset | v1.3.0 N50 | v1.3.0 Contigs | v1.3.0 QV (adj) | v1.3.0 Wall (s) | v1.3.0 RAM (GiB) | v1.2.0 Wall (s) / RAM (GiB) |
|---|---:|---:|---:|---:|---:|---:|
| V. cholerae Illumina PE | 177.713 kb | 449 | 32.94 | 79.39 | 2.300 | 70.09 / 3.226 |
| P. aeruginosa Illumina PE | 321.262 kb | 119 | 44.91 | 100.01 | 1.816 | 89.96 / 2.916 |

### Human Diploid Benchmarks (HG002 Real-Parent Trio, Real Hi-C, & Human ONT)

| Benchmark | Primary N50 | Phasing (W / H) | Base Quality (QV) | Wall | Peak RAM |
|---|---:|---|---:|---:|---:|
| v1.3.0 Real-Parent Trio (chr20) | 36.532 Mb | W 0.123% / 0.124%, H 0.073% / 0.073% | 67.19 | 200.20 s | 2.853 GiB |
| v1.3.0 Real Hi-C (chr20, 100%) | 64.862 Mb | W 0.170% / 0.195%, H 0.561% / 1.435% | — | 161.87 s | 2.056 GiB |
| v1.3.0 Real-Parent Trio (chr1, 32 CPUs) | 145.813 Mb | W 0.111% / 0.173%, H 0.068% / 0.112% | 63.548 | 754.06 s | 6.385 GiB |
| v1.3.0 Human ONT (chr20, 3.51 Gb, unpaired*) | 27.828 Mb | Unphased ONT-only (pri/h1 NG50 34.09 / 33.41 Mb, h2 12.46 Mb, 0 false joins [100 kb rule], 99.46% complete) | 25.25 (T2T) | 754.67 s | 7.016 GiB |

*Unphased ONT-only row (26% / 24% wrong-parent markers without parental or Hi-C reads; v1.2.0 did not finish within 3,600 s in an earlier 30-vCPU run). On chr20 Real Hi-C (matched 30-vCPU run: 213.80 to 161.87 s, 2.087 to 2.056 GiB), one contig spans 97% of the chromosome (64.06 Mb of 66.07 Mb) across 100%, 50%, and 25% Hi-C depths with balanced haplotypes (66.24 / 67.20 Mb) and 3/3 bit-exact shuffled-mate nulls. On chr20 1-flowcell human ONT (3.51 Gb), v1.3.0 finishes in 754.67 s at 7.016 GiB (27.828 Mb primary N50, 34.09 / 33.41 Mb NG50, 0 false joins, 99.46% diploid k-mer completeness, 25.25 T2T-HG002v1.1 31-mer QV), whereas v1.2.0 exceeded 3,600 s in earlier profiling (unpaired capability row). On full 3.1 Gb human HG002 Real-Parent Trio WGS (32 CPUs, recorded on a pre-v1.2.0 build), CARINA achieves 90.00 Mb primary N50, 57.94 / 66.11 Mb collinear-block NGA50, 69.37 read QV, and 62.86 GiB peak RAM (1.89x lower than hifiasm 0.25.0's 118.99 GiB).

## Null Calibration, Determinism, & Hardening

- **5/5 Mandatory Null Classes (0 false calls):** Depth-skew null (0 false contigs), row/column shuffle + all-RC + 50%-RC invariance (0 flips across 8 real controls), deterministic seed-free execution (1t == 4t == 8t bit-exact on both strand-asymmetric ONT and diploid HiFi), Trio parental role-swap symmetry (0 diffs), and structureless pure-noise nulls at 100k / 500k / 2,000k bp + 3/3 chr20 shuffled-mate Hi-C nulls (0 false contigs, 4/4 bit-exact).
- **8/8 Structural Stress Suite & Contamination Stall Cure:** All 8 structural fault classes pass cleanly, monotone low-copy plasmid recovery preserves 3/3 and 4/4 circular replicons at 7% chromosome depth, and 100x 1.5 Mb chromosome + 1x 6 Mb foreign ONT yields an exact 1,500,000 bp circular chromosome (0 base errors) plus 121 kb in 2 small foreign contigs, finishing in 18.26 s at 1.56 GiB on 30 threads (303 s on 2 threads, vs v1.2.0 failing to finish within 1,500 s on 2 threads).
- **Known Limitations & Honest Tradeoffs vs v1.2.0:**
  - On multiplexed 675x *V. cholerae* ONT containing cross-barcode foreign molecules, monotone low-copy replicon preservation keeps cross-barcode molecules alongside the two *V. cholerae* chromosomes (8 to 12 contigs, whole-file `-f 0` QV 43.18 to 31.82) while cutting runtime 5.15x (1,633 s to 317 s) and RAM 2.0x (8.61 to 4.34 GiB).
  - On HG002 chr20 Real-Parent Trio, H1 N50 splits at one break (23.26 to 12.74 Mb), while Primary N50 (36.53 Mb), H2 N50 (35.15 Mb), and All N50 (25.85 Mb) hold unchanged while wall time drops 2.06x (412 s to 200 s) and H1 switch/Hamming improve.
  - On *D. melanogaster* F1 HiFi, peak RAM rises modestly (6.41 to 7.48 GiB; `-f 0` QV 55.95 to 55.34) while wall time drops 1.75x (1,176 s to 672 s) and Primary N50 rises from 20.87 to 21.68 Mb.
  - On *L. monocytogenes* ONT, one small secondary contig appears (1 to 2 contigs, QV Inf to 74.84, N50 2.94 Mb unchanged) while wall time drops 1.67x (347 s to 208 s) and RAM drops 25% (3.31 to 2.49 GiB).
  - See `C3_CONSTANT_AUDIT.md` for the complete mechanical audit of all 285 named C++ constants.

## v1.2.0 (2026-12-27)

### Major Highlights
- **Universal peak RAM reduction across all 19 paired benchmarks (11% to 75% less RAM, zero exceptions):**
  - Paired-end Illumina short reads (32-shard streaming): *V. cholerae* PE drops 3.98x (12.79 to 3.21 GiB) and *P. aeruginosa* PE drops 3.74x (10.97 to 2.93 GiB, while cutting contigs 44% from 206 to 115, lifting N50 321.3 to 340.2 kb, and lifting QV +0.41 to 45.02).
  - Noisy ONT and hybrid: *S. cerevisiae* ONT drops 2.05x (6.97 to 3.40 GiB) with +0.83 QV (54.62), *L. monocytogenes* ONT drops 1.88x (6.17 to 3.29 GiB), *E. coli* 25922 ONT drops 43.9% (5.72 to 3.21 GiB), and *V. cholerae* 675x ONT drops 17.6% (10.52 to 8.66 GiB) while running faster (1,446 vs 1,526 s).
  - Eukaryotes and human diploid: *C. elegans* drops 46.3% (7.04 to 3.78 GiB) with +1.32 QV (60.87), *A. thaliana* drops 21.8% (5.74 to 4.49 GiB) and runs 21.5% faster (487 vs 620 s), *D. melanogaster* F1 drops 17.2% (7.78 to 6.44 GiB) while lifting N50 (20.62 to 20.87 Mb) and QV (55.83 to 55.95), HG00733 MHC drops 38.4% (0.73 to 0.45 GiB), HG002 chr20 Real-Parent Trio drops 20.6% (3.64 to 2.89 GiB) while running 19.5% faster (274.2 vs 340.5 s) and lifting QV to 67.38, HG002 chr20 Real Hi-C drops 27.1% (2.87 to 2.09 GiB) while rebalancing haplotype lengths from 72.9 / 60.5 Mb to 66.2 / 67.2 Mb (true 67.0 / 66.1 Mb; H1/H2 Hamming 0.577% / 1.443% vs 0.451% / 2.033%, total wrong markers 1,994 to 1,984), and HG002 chr1 Real-Parent Trio† drops 19.9% (7.69 to 6.15 GiB) and runs 8.5% faster (848.8 vs 927.2 s).
- **8 first-principles multi-coverage, phasing, routing, spectrum, and spectral-rank fixes (`0/8 -> 8/8` healthy):**
  - Component-local depth & locus scaling in `CopyFlowModel`, `StringGraphEngine`, and `PrimaryWalks` eliminates diploid collapse and primary duplication on multi-coverage chromosomes/aneuploidies/species.
  - Uniform monotone per-contig `artefact_bar = max(kConsensus, flow_depth * flow_alike)` eliminates the v1.1.0 non-monotone multi-plasmid drop (`3/3` circles on `two7`, `4/4` circles on `three7`).
  - Fenwick collinear allelic-share Hi-C weighting (`origin.hpp`) eliminates segmental-duplication phase inversions and rebalances HG002 chr20 Hi-C haplotype lengths to 66.2 / 67.2 Mb (matching the true 67.0 / 66.1 Mb chromosome lengths).
  - Base-mass read-containment fallback (`main.cpp`) eliminates single-outlier long-read wipeouts on Illumina PE datasets.
  - Exact sequencing-error bubble test (`carina_short_multik.hpp`) replaces hardcoded `0.20 / 80 / 50% vs 5%` cutoffs and recovers 99.5% of 30x minor bacterial strains in Illumina PE mixtures.
  - Lowest-peak Poisson-rise k-mer spectrum valley (`kmer_spectrum.hpp`) prevents deep plasmids from swallowing chromosomes into the error tail.
  - Statistical parental-marker evidence check (`main.cpp`) replaces the hardcoded `n_h1 * 200 < Nr` Trio crash, enabling valid IBD/homozygous/male-X Trio assemblies with a clean warning.
  - Scale-invariant normalized `bethe_hessian_spectral_rank` (`src/carina/gpu_bethe.py`) fixes scale-invariance and 1D banded-graph rank inversions.
- **Thread-deterministic unsupervised latent pore-strand polishing (`shown_versions.hpp`) with zero-constant LOO predictive gate:** Fixed-point `mol_llr_fp` guarantees bit-exact 1t/4t/8t invariance even on strand-asymmetric ONT reads.
- **Bit-exact alignment/polish speedups, 8 retired C3 constants, and memory-safety hardening:** L1 2-row ping-pong `ReadErrors::show`, zero-rebuild doubling-band `EditDistance`, parallel `build_from_contigs` with early CMS release, `active_rids` Pass-2 polishing, `cached_rle`/`dirty_ctg` incremental polishing, `prefetch_span()`, glibc `mallopt(M_MMAP_THRESHOLD, 4 MiB)`, 5 retired `ovl_graph.hpp` + 3 retired `hpc_seed.hpp` constants, 10/10 GCC & Clang `-Wall -Wextra -Werror -ftrivial-auto-var-init=pattern`, and 98/98 unpacked-sdist pytest.

## v1.1.0 (2026-12-26)

### Major Highlights
- **One unified strand-symmetric engine across HiFi, ONT, and unlabeled hybrids:** Deleted the legacy 11-header in-memory Branch 2B engine and all error-rate routing cliffs (`kAutoExtMaxEpsHpc`, bimodal 4%/5% guard). PacBio HiFi, R10.4.1 ONT, noisy ONT, and mixed short+long hybrids now run through one disk-backed copy-number-flow engine with zero technology flags and 0-flip bit-exact 50% per-read reverse-complement invariance across all tested real datasets.
- **Massive ONT and hybrid accuracy, contiguity, speed, and RAM leaps (matched 30-vCPU hardware vs v1.0.0):**
  - *V. cholerae* 675x ONT: primary N50 jumps 71.2x (43.2 kb to 3.08 Mb, 4 contigs with 2 circles, above Flye's 3.06 Mb), peak RAM drops 1.91x (20.04 to 10.49 GiB), absent 31-mers drop 217x (215,331 to 994; raw QV 30.92 to 51.17, adjusted QV 30.87 to 47.75; Flye retains higher whole-file QV at 54.0).
  - *V. cholerae* 675x ONT+Illumina hybrid: runs cleanly in the same unified engine (4 contigs, 2 circles, 3.08 Mb N50 = 2.76x SPAdes, raw QV 51.41, 10.53 GiB RAM, 0-flip 50%-RC invariance).
  - *L. monocytogenes* ONT: 1 exact 2.945-Mb circle (down from 11 contigs / 1.30 Mb), 0 absent 31-mers (QV Inf vs 45.26), 290 s vs 385 s, 6.23 vs 10.19 GiB RAM.
  - *E. coli* ATCC 25922 ONT: primary N50 jumps 3.02x (1.70 to 5.13 Mb, 4 circles, 6 primary contigs down from 153), 0 absent 31-mers (raw QV Inf, adjusted QV 64.96 vs 30.46 = +34.5 QV), 2.64x faster (494 to 187 s), 2.65x less RAM (15.16 to 5.72 GiB), 0-flip 50%-RC invariance.
  - *S. cerevisiae* ONT: contigs drop 10.3x (269 to 26, closed 84.3-kb mitochondrial circle), N50 rises 653 to 801 kb (tying hifiasm/Flye (802 kb)), QV rises +19.9 (33.86 to 53.79, beating hifiasm `--ont`'s 50.31), 2.91x faster (584 to 200 s), 2.02x less RAM (13.96 to 6.92 GiB).
- **Eukaryotic and microbial HiFi breakthroughs:** *C. elegans* primary N50 doubles to 10.41 Mb (2.06x LJA/hifiasm, QV 59.55); *D. melanogaster* F1 adjusted QV jumps +23.0 (32.81 to 55.83, all-contig N50 11.48 to 12.64 Mb > hifiasm, primary contigs 584 to 346); *A. thaliana* adjusted QV jumps +20.1 (38.07 to 58.21 > LJA, primary contigs 135 to 85, RAM 5.57 to 5.40 GiB); *S. pombe* 20x and 30x both hit 0 absent 31-mers (raw QV Inf, adjusted QV 76.42 and 78.56); human HG00733 MHC drops absent 31-mers 52x (261 to 5, raw QV 74.90) in 11.5 s.
- **Human diploid Trio, Hi-C, and 3.1-Gb WGS engineering:**
  - HG002 chr20 Real-Parent Trio (independent HG003/HG004 parents) improves both switch rates (0.125% / 0.129% vs 0.134% / 0.134%) and haplotype 1 Hamming error (0.079% vs 0.094%; H2 0.075% vs 0.074%), raises all-contig N50 (24.06 to 25.85 Mb), lifts diploid adjusted QV by +8.83 (58.05 to 66.87), runs 1.55x faster (243.3 vs 376.8 s), and passes 4/4 bit-exact 50%-RC invariance.
  - HG002 chr20 Real Arima Hi-C spans 97% of the chromosome in one haplotype 1 contig (64.06 Mb of 66.07 Mb, 1.82x v1.0.0's 35.15 Mb) at 0.141% switch / 0.451% Hamming error, with 4/4 bit-exact shuffled-mate null parity.
  - Added lossless `RunQuality::index`, compact flat `ParentMarkers` (`789 MiB` for 138M parental hap-mers), crash-safe 16-shard anonymous `OvlSpill` (cutting 3.1-Gb WGS OVL peak RAM from 90.13 GiB to 56.20 GiB and CopyFlow+SG peak RAM to 64.41 GiB), 256-run checkpointed `shown_versions.hpp`, L1-cached `EditDistance::prepare()`, adaptive `read_choice.hpp` `word_budget`, and zero-constant convex-kink dual pricing in `copy_flow.hpp` (`95/95` copy-flow tests passing).
  - Fixed a `0 / 0 = -nan` edge case in `read_errors.hpp` when a read-length class has zero aligned observations and packaged `tests/data/*` in `MANIFEST.in` (`84/84` unpacked-sdist pytest + `twine check --strict` passing).

## v1.0.0 (2026-12-25)

### Major Highlights
- **Unified single-binary, zero-switch genome assembly engine:** One default command automatically routes paired-end Illumina short reads, high-accuracy PacBio HiFi and R10.4.1 ONT reads, noisy ONT reads, and mixed short+long hybrid inputs without technology flags or genome-size switches.
- **Full 3.1-Gb human HG002 diploid WGS:** 2.02 h and 64.9 GiB RAM for real HG003/HG004 parental Trio (4.27x faster and 1.82x lower RAM than hifiasm, exact T2T reference QV 59.9 / 60.3, 3.66x lower switch error, 3.1x fewer large structural errors per haplotype (18 vs 55)); 1.81 h and 66.2 GiB for HiFi-only with both haplotypes above QV 60.
- **Real Arima Hi-C chromosome phasing (zero parents):** 0.215% Hamming error on chr20 (2.32 GiB RAM at 16 CPUs = 7.4x less than hifiasm + Hi-C, 0/0/0 structural errors) and 0.258% local / 0.620% pooled Hamming error on 248-Mb chr1 (70.44 Mb NGA50, 99.98% coverage, QV 61.3, 6.76 GiB RAM).
- **4.98-Gb *Arabidopsis thaliana* default CLI fixed:** Runs cleanly with zero flags (135 primary contigs, 6 circular, N50 22.14 Mb, NGA50 7.81 Mb, 99.74% coverage, yak QV 38.1, 4.92 GiB RAM), eliminating the v0.8.0 default-mode crash.
- **Large microbial & eukaryotic speed and memory leaps:** *K. pneumoniae* HiFi drops 8.2x in peak RAM (12.19 to 1.48 GiB), runs 8.4x faster (953 to 113 s), closes into 3 circular contigs (down from 15), and reaches zero k-mer errors (yak QV Inf vs 55.3); *E. coli* CFT073 R10.4.1 ONT raises alignment-broken NGA50 26% (1.37 to 1.72 Mb), cuts misassemblies 2.3x (21 to 9), mismatches 2.2x (34.1 to 15.5 per 100 kb), and indels 7.3x (49.6 to 6.8 per 100 kb), gains +6.7 adjusted QV (35.6 to 42.2, raw QV 55.7), runs 5.5x faster (377 to 69 s), and uses 6.4x less RAM (5.08 to 0.79 GiB; raw N50 5.23 to 4.27 Mb). Relative to v0.8.0's human table, WGS Trio hap 2 Hamming moved from 0.082% (target-derived k-mers) to 0.142% (independent HG003/HG004 parental reads), and chr20 HiFi-only Hamming moved from 0.90% / 1.49% on 0.31-Mb unitigs to 26.3% on 25.85-Mb contigs (cut to 0.215% with Hi-C).
- **Zero-regression parity & safety:** Preserves bit-exact v0.8.0 parity on Illumina paired-end, hybrid, and noisy ONT benchmarks, preserves bounded BAM header parsing, in-memory safety guards, UL+Hi-C ordering fixes, and `-ffp-contract=off` cross-platform determinism across Linux and macOS.

## v0.8.0 (2026-12-24)

- **Large ONT, hybrid, and ultra-deep-coverage gains (in-memory engine, zero new tuning knobs; all RAM in true GiB = peak_rss_mb / 1024):**
  - *E. coli* CFT073 ONT R10.4 (matched 8 threads): contigs drop from 49 to 38, total size drops from 5.98 Mb to 5.77 Mb (QUAST duplication 1.135 to 1.096), NGA50 jumps +75% (780 kb to 1.37 Mb), misassemblies drop from 29 to 21, mismatches fall 42% (58.3 to 34.1 per 100 kb), indels fall 40% (82.3 to 49.6 per 100 kb), adjusted yak QV rises +2.1 (33.5 to 35.6), wall time improves (444 s to 413 s), and peak RAM drops from 7.0 to 6.3 GiB (N50 5.235 Mb to 5.228 Mb).
  - *L. monocytogenes* ONT (matched 8 threads): contigs drop 6.1× (67 to 11, 1 circular), adjusted yak QV jumps +12.0 (36.2 to 48.3), mismatches fall 78% (5.99 to 1.29 per 100 kb), indels fall 69% (7.85 to 2.42 per 100 kb), duplication drops (1.151 to 1.109), misassemblies drop (5 to 4), wall time drops 2.01× (2,542 s to 1,264 s), and peak RAM drops 2.22× (22.6 to 10.2 GiB).
  - *K. pneumoniae* HiFi (matched 8 threads): contigs drop from 17 to 15, adjusted yak QV rises +9.5 (45.8 to 55.3), peak RAM drops (16.1 to 15.4 GiB), and N50 (5.41 Mb), NGA50 (120 kb), duplication (1.027), and misassemblies (83) stay identical (wall time 947 s to 986 s).
  - *E. coli* ATCC 25922 ONT (matched 8 threads): N50 rises +62% (1.05 Mb to 1.70 Mb), NGA50 rises +25% (827 kb to 1.03 Mb), mismatches drop 20% (29.5 to 23.6 per 100 kb), indels drop 47% (44.8 to 23.5 per 100 kb), adjusted yak QV rises +1.7 (26.2 to 27.9), wall time drops (2,173 s to 2,059 s), and peak RAM drops 3.3 GiB (20.9 to 17.5 GiB), trading contigs (139 to 153), duplication (1.392 to 1.644), and misassemblies (23 to 35).
  - *S. cerevisiae* ONT (matched 8 threads): N50 rises +6.5% (613 kb to 653 kb), NGA50 rises +21% (202 kb to 245 kb), mismatches/indels improve slightly (502.9/109.4 to 501.7/107.6), wall time drops 1.28× (2,542 s to 1,988 s), and peak RAM drops 1.0 GiB (17.1 to 16.1 GiB), trading contigs (266 to 269), duplication (1.250 to 1.386), and misassemblies (268 to 274).
  - Ultra-deep 675× *V. cholerae* ONT (matched 16 threads): wall time drops 2.65× (3,993 s to 1,505 s), peak RAM drops 3.02× (65.0 to 21.5 GiB), contigs drop (1,438 to 1,314), N50 rises (41.3 to 43.2 kb), QUAST duplication drops (2.247 to 2.060), misassemblies drop (129 to 117), and indels drop 26% (83.4 to 61.7), trading alignment-broken NGA50 against the distant N16961 strain reference (1.01 Mb to 550 kb) and mismatches (578.2 to 584.9).
  - Ultra-deep 675× *V. cholerae* ONT+Illumina hybrid (16 threads): v0.7.0 timed out past 5,000 s at 16 threads (completing in 2,842 s and 71.5 GiB at 32 threads); v0.8.0 completes at 16 threads in 2,154 s and 27.2 GiB RAM (2.63× lower RAM), cutting contigs 35% (2,582 to 1,673), QUAST duplication 18% (2.220 to 1.813), misassemblies 2.2× (246 to 111), and indels 36% (114.6 to 73.1), trading NGA50 against N16961 (352 kb to 216 kb). *V. cholerae* Illumina (8 threads) preserves bit-exact assembly parity (522 contigs, N50 178.0 kb, dup 1.001, 13.1 GiB; wall 122 s to 129 s).
- **Sequence-only 2-hash background-debiased regime EM (`em_regime.hpp`, `carina_ext_store.hpp`):** replaces FASTQ Phred-quality features with a 2-hash Bloom solid 21-mer survival estimate debiased by exact singleton collision probability `f_bg = P(seen1_a) * P(seen1_b)`, plus missing-data marginalization for short reads with zero sampled probes and Voronoi-weighted full-corpus 2D EM in `--external-mem`. Output is bit-exact invariant across FASTQ, FASTA, Q30, shuffled reads, and global reverse-complement (5/5 bit-exact match on *E. coli* CFT073 ONT).
- **Zero-floor localized Pre-EC backbone saturation & minority-regime calibration (`carina_ec_poa.hpp`):** compacts only when > 1/3 of solid probe mass sits above `K_CAP = 120` and expected window probe density `(1500 >> pre_shift) >= 8`. Leaves standalone unsaturated genomes and high-Gbp thin-sampled inputs untouched and preserves reads with `tot_sat == 0` (when a very high-copy plasmid pushes dataset-wide excess mass above 1/3, chromosomal reads overlapping saturated peaks/repeats can still be compacted — e.g., adding a 30,000× plasmid to real CFT073 cuts runtime 2.8× and RAM 1.8× while moving contigs from 38 to 46). Compacts `long_ids`, `cur_seqs`, `cur_reg`, and `cur_phys_neg` in lockstep. Adds deterministic minority-regime calibration top-up (`>= 6` reads per active regime) so < 3% ONT regimes in deep HiFi hybrids always calibrate in both EC rounds.
- **Per-contig 80× polisher cap, continuous 6-null strand-bias screen, phased bubble threshold & full 64-bit widening (`carina_ec_poa.hpp`, `carina_phased_graph.hpp`, `short_sa_lcp.hpp`, `common.hpp`, `main.cpp`):** replaces global polishing caps with per-contig 80× syncmer budgets so high-copy plasmids cannot starve chromosomes; replaces discrete strand-bias thresholds with a continuous 6-null Beta-Binomial model; refines diploid triangle-bubble calling (`ins_rle >= 150` RLE bp and `arms_phased` in `carina_phased_graph.hpp`); widens `PoaWorkspace` offsets, `SeedSpan` coordinates, and `short_sa_lcp` indices to 64-bit; adds group-theoretic strand-parity tie-breaking on exact duplicate reads.
- **Community memory-safety & BAM hardening (PR #4, PR #5):** includes upstream BAM header overflow/allocation bounds (`tests/test_bam_header_bounds.py`) and in-memory Step 7 indel-resync bounds, Stage-1 buffer release, homopolymer-window clamping, strict-weak-ordering comparators, and `stitch_rle_chain` bounds (`tests/test_inmem_memory_safety.py`).
- **Known limitation (pre-existing from v0.7.0):** on simulated 700 kb circular genomes containing seven identical 5.5 kb repeats at 60× coverage and 1% error, both v0.7.0 and v0.8.0 truncated 28–71% of the genome on 2 of 36 random seeds while still reporting a closed circle; tracked for v0.9+.

## v0.7.0 (2026-12-19)

- **2.6–2.7× jump in 3.1-Gb human WGS contiguity (`--external-mem`):** on full HG002 Trio HiFi (109.07 Gb, 6.83M reads, 32-thread x86_64 CPU), contig N50 rises from 5.90 / 6.37 Mb to 16.05 / 16.52 Mb (NG50 16.76 / 16.61 Mb; alignment-broken NGA50 against T2T HG002v1.1 rises 2.55× / 2.52× from 6.51 / 6.56 Mb to 16.60 / 16.52 Mb; max contig 58.52 / 79.65 Mb, up from 32.94 / 37.27 Mb).
- **Large base-accuracy, phasing, speed, and memory gains at WGS:** overall yak QV_adj increases +7.43 / +6.64 from 50.91 / 50.75 to 58.34 / 57.39 (60.63 / 61.59 on contigs ≥ 1 Mb, covering 2.62 / 2.74 Gb across 267 / 277 contigs). Switch error drops to 0.1948% / 0.1411% and Hamming error to 0.1135% / 0.0821% (both lower than v0.6.1 and hifiasm 0.25.0). Structural splits drop to 2 / 4 at ≥ 10 kb and 0 / 0 at ≥ 50 kb (vs hifiasm 0.25.0 at 32 / 33 and 24 / 28), with 0 same-prefix duplicate contigs ≥ 1 Mb across haplotypes. Wall time drops 53 min from 5.63 h to 4.74 h (1.82× faster than hifiasm 0.25.0 at 8.62 h), and peak RSS drops from 106.3 GB to 103.7 GB (14.3 GB below hifiasm 0.25.0).
- **Chromosome-scale and 5-Mb wins:** 5-Mb HG002 chr20:10–15 Mb Trio resolves into 2 end-to-end contigs (1 per haplotype, 5.05 / 5.05 Mb, Hap1 0.00% switch / 0.00% Hamming / QV_adj 58.40) in 49.2 s. Full chr20 Trio (66.5 Mb) NGA50 jumps 2.25× / 3.35× to 22.83 / 26.52 Mb (exceeding hifiasm 0.25.0 on Hap2 at 25.21 Mb) with 0 / 0 splits ≥ 10 kb, QV_adj 55.56 / 56.65, in 4.06 min and 9.16 GB RAM; full chr20 HiFi-only N50 rises to 310.3 / 235.0 kb (QV_adj 52.68 / 53.59). blind chr1 Trio (248 Mb) NGA50 jumps to 40.50 / 11.75 Mb (N50 14.98 / 10.25 Mb, max 42.98 / 40.56 Mb, QV_adj 67.47 / 57.60, 14.7 min, 29.1 GB RAM).
- **Short-read paired-end gap closure (`carina_short_multik.hpp`):** replaced the three hardcoded 380 / 400 / 420 bp gap-closure ceilings with the empirical insert-size upper bound `clamp(ins.ins_hi, 200, 4096)` (falling back to `max_read_len` when single-end or non-finite), and added exact directed-cycle refusal (reverse-BFS + Kahn peel on the co-reachable local BFS subgraph) to prevent collapsing tandem repeats inside closed gaps (2 new regression tests).
- **Algorithmic changes (6 files: `carina_ext_{ec_ovl,graph,index,store}.hpp`, `main.cpp` external-memory branch, and `carina_short_multik.hpp`; zero new tuning knobs; remaining 9 in-memory headers byte-identical to v0.6.1):**
  - *Error correction & polishing (`carina_ext_ec_ovl.hpp`, `carina_ext_graph.hpp`):* added end-to-end overhang screening (`clamp(aln_len / 10, 80, 250)`) to EC neighbor alignments, empirical error calibration, and chunked polishing; replaced the diploid-only EC neighbor filter with a multi-copy binomial GLRT plus strand-concordant PSV preservation; widened `InsVote` from 1–3 to 1–6 RLE tokens; folded in bit-exact zero-memset banded DP/X-drop, 16-byte packed minimizer hits, and prefix-sum homopolymer consensus; added IDF contig-candidate weighting in polishing.
  - *Overlap & repeat recovery (`carina_ext_ec_ovl.hpp`, `carina_ext_index.hpp`, `carina_ext_store.hpp`):* added exact homopolymer-masked dual Trio hap-mer labeling (`max_hp = 11`, stride 4) so RLE-space EC collapse of long homopolymers cannot flip post-EC read labels; added a two-tier sparse-to-dense low-copy overlap pass using the calibrator's own seed-survival bound (`floor(0.375 / eps)`) for seed-starved reads; added bounded canonical dead-end contained-read bridge rescue (≤ 4 hops, ≤ 64 expansions) and balanced per-haplotype candidate quotas for unphased reads.
  - *String-graph untangling (`carina_ext_graph.hpp`):* added tiling-deduplicated Trio interior polarity; replaced the fixed-sweep phase-flow pass with an exact 3-bit monotone worklist fixed point for cross-phase diagonal, trapezoid, and short Z-bar pruning; added symmetric Y-fork 2n homozygous suffix duplication; added exact-RLE parallel-arm deduplication, local containment removal, k-arm diploid bubble thinning, dominated-chord pruning (exact integer cross-product comparator), and Trio K_{2,2} resolution; unified closed 2-exit unphased superbridge reduction with coverage-deduplicated polarity; fixed single-parental 1n chains from being duplicated into both haplotypes across 0/0 bubbles during bubble-chain emission; fixed `find_exact_base_splice` to search from the overlap midpoint.
- **Graph-cleaning mass budget & honesty:** across 6.19 Gb of diploid WGS assembly, `sb_bp` (14.00 Mb, now also counting same-polarity non-identical parallel-arm drops), `iso_bp` (3.50 Mb), and `trim_bp` (5.00 Mb) total 22.50 Mb (0.363%).

## v0.6.1 (2026-12-19)

- Built `carina_core` with `-fPIE -pie` (`ET_DYN`) on Linux so `auditwheel`/`patchelf` repair cannot emit a non-PIE `ET_EXEC` executable vulnerable to `PT_DYNAMIC`/read-only page overlap on glibc 2.39+.
- Strengthened `CIBW_TEST_COMMAND` in `.github/workflows/publish.yml` to verify `ET_DYN` (Linux) and execute `carina_core --help` (asserting no fatal signal) before publishing wheels to PyPI.

## v0.6.0 — 2026-12-19

- **External-memory diploid assembly & polishing upgrade (`carina_ext_ec_ovl.hpp`, `carina_ext_graph.hpp`, `carina_ext_store.hpp`):** strict dominance over v0.5.0 across every human HiFi scale with zero in-memory regressions against v0.5.1.
- **Full 3.1-Gb diploid human HG002 Trio WGS (32-thread x86_64 CPU, 109.07 Gb, 6.83M HiFi reads):** completes in 5.63 h (2.99 h faster than hifiasm 0.25.0's 8.62 h) at 106.31 GB peak RSS (11.69 GB less than hifiasm's 118.0 GB). Contig N50 rises 3.1× / 2.9× to 5.90 / 6.37 Mb (max 32.9 / 37.3 Mb), switch error drops to 0.215% / 0.173% (beating hifiasm's 0.278% / 0.177%), Hamming error drops to 0.132% / 0.104% (beating hifiasm's 0.186% / 0.119%), and yak QV_adj reaches 50.91 / 50.75 overall (60.25 on hap1 ≥ 1 Mb contigs = 2.549 Gb across 495 contigs).
- **5-Mb, full chr20, and blind full chr1 HG002 HiFi:** 5-Mb Trio collapses from 229 contigs (141.9 / 123.3 kb N50) to 3 contigs (4.12 / 5.05 Mb N50, Hap1 0.00% switch / 0.00% Hamming / QV_adj 58.13); full chr20 Trio jumps 2.8× / 2.3× in N50 to 10.13 / 7.92 Mb in 4.81 min and 8.97 GB RAM; blind full chr1 Trio doubles N50 to 5.16 / 6.66 Mb (99.39% / 98.70% unique reference coverage, 0 supplementary misjoins, 29.15 GB RAM).
- **Diagnostics & honesty:** remaining WGS N50 (5.9–6.4 vs 61.8–69.5 Mb) and overall QV (50.9 vs 63.5) gaps stem from 12,879 small < 50 kb contigs (0.306 Gb) in centromeric/satellite arrays masked by `max_occ_contig = 64` before polishing; total C1/C2/C3 graph-cleaning drop counters (`sb_red`, `trim_bp`, `iso_drop`) remove only 0.204% of 6.30 Gb.
- **Portable macOS OpenMP & strict RFC 8259 JSON:** guarded `#include <omp.h>` across all 11 C++ headers plus Apple Clang OpenMP fallback in `assembler.py` and `tests/test_carina.py` so macOS builds cleanly with or without `libomp`; replaced non-standard `Infinity` JSON literals in `benchmarks/blind_holdout_genomes.json` and `benchmarks/real_dev_genomes.json` with strict RFC 8259 `null` + `yak_qv_zero_errors: true`.

## v0.5.1 — 2026-12-18

- Canonicalized reads before sanitizing ambiguous N/IUPAC bases so reverse-complement invariance holds across FASTQ, BAM (`0x10`), and external-memory loading and Trio hap-mer counting skips `N`-spanning 31-mers (#2, @birnayt).
- Validated paired `--reads2`, parental files, `.yak` inputs, and incompatible flags during streaming peek (fixing silent exit-0 on empty inputs and asymmetric `-1`/`-2` mate-length routing; #3, @birnayt).

## v0.5.0 — 2026-12-17

- **External-memory sharded WGS engine (`--external-mem`):** 64-shard 2-bit streaming store with optional parental `.yak` trio databases (`--hap1-yak`/`--hap2-yak`, `--primary`, `--hap1`/`--hap2`), selected explicitly via `--external-mem`, `--hap1-yak`/`--hap2-yak`, or comma-separated multi-file `--reads` (no automatic size switch; pass `--external-mem` for large single-file HiFi sets and concatenate multi-file ONT runs for the in-memory engine). Validated for HiFi long reads; BAM inputs and mixed short/long multi-file lists fail cleanly with exit code 2.
- **LCHIL SNP lifting, coalescent LLR, cavity Ising BP, and insertion-complete polishing (ext-mem):** lifts 192/192 trinucleotide SNP classes out of homopolymers (`common.hpp`), applies exact without-replacement coalescent LLR and damped cavity Ising BP across compacted unitigs, and restores 197–258 bp of sparse insertion consensus edits.
- **HG002 chr20:10–15 Mb (`--external-mem`, `benchmarks/v050_breakthrough.json`):** Trio switch error drops 2.6× (0.8517% → 0.3297%, matching/beating hifiasm 0.25.0's 0.38% / 0.47% on switch rate) and HiFi-only switch error drops 2.3× (1.0366% → 0.4449%), with raw yak QV up +0.30 to +1.18 across haplotypes. Trade-off: Trio emits 229 contigs (14.45 Mb, N50 141.9 / 123.3 kb) vs v0.4-ext's 161 contigs (14.08 Mb, 323.4 / 298.3 kb) and hifiasm's 3 contigs (10.14 Mb, 4.75 / 5.06 Mb N50).
- **Zero in-memory regressions:** the default in-memory engine keeps v0.4.0's `bethe_potts_phase.hpp`, `carina_ec_poa.hpp`, and `carina_phased_graph.hpp` verbatim, remaining byte-for-byte identical to v0.4.0 across all single-sample and `--maternal`/`--paternal` trio runs.
- **Community PR #1 + BAM hardening & unified `trio_mode`:** removes the 1,000-record BAM peek cap for order-independent mixed-length uBAM handling, validates BAM record geometry (`l_seq` vs `block_size`) during peek, and unifies `trio_mode` (`"full_trio"` / `"proband_only"`) across engines.
- **Full 3.1-Gb HG002 WGS receipts (`benchmarks/hg002_wgs_3gb_scaling.json`, `figures/fig4_hg002_wgs_3gb.png`):** measured on the v0.4 external-memory engine (not yet re-run on v0.5.0): 5.94 h vs hifiasm 8.62 h (1.45× faster), 105.4 GB vs 118.0 GB peak RAM, switch 0.25%–0.30%, N50 1.90–2.21 Mb, QV 49.5–49.6.
- **Verification:** 49/49 pytest passing, ASan/UBSan clean, `-Wall -Wextra -Werror` zero warnings, precompiled compiler-free platlib wheel verified.

## v0.4.0 — 2026-12-17

- **Trio binning:** k = 31 parent-unique hap-mers label proband reads; three damped neighbor-propagation rounds plus junction and bridge locking spread the phase. Real GIAB HG002 chr20:10–15 Mb Hamming error drops from 26–29% (proband only) to 1.26% / 1.62%; on the chr20 CMRG region it reaches 7.53% / 1.22% (hifiasm trio: 17.20% / 2.40%). Illumina 2×150 parents give ≤ 1.1% mixing.
- **Native BGZF long-read uBAM/BAM input,** 100% bit-exact with the equivalent FASTQ run.
- **Experimental single-parent duo mode** (`--maternal` or `--paternal` alone).
- **Clear exit code 2** for unusable inputs (shallow, unrelated, empty, or corrupt parental files; short-read probands with parents; short-read BAM).
- **Compiler-free native wheels.**
- Single-sample output is byte-for-byte identical to v0.3.0 across all 9 real development and blind genomes and 87 synthetic truth sets. 36/36 tests pass; ASan/UBSan clean.

## v0.3.0 — 2026-12-17

- Pileup-mixed error parameters with a strand-concordance G-test, scale-free neighbor-degree outlier exclusion, a one-sided unspanned-overhang MDL chimera filter, and a ≥ 2% heterozygous-span gate for second-haplotype chains.
- *E. coli* ONT contigs 145 → 49 and N50 1.46 → 5.24 Mb (matching Flye); *B. subtilis* ONT NGA50 3.21 Mb (+49% vs Flye); blind *S. aureus* ONT 2.90 Mb N50 / QV 19.6 in 2× less time than Flye and 3× less RAM than `hifiasm --ont`.
- Compiler-free native wheels. Validated through 12 Mb microbial and yeast genomes; human-scale assembly is future work. 33/33 tests pass.

## v0.2.0 — 2026-12-16

- First release: one unified haplotype-resolved assembler across Illumina, PacBio HiFi, ONT, and unlabeled hybrid mixes (C++20/OpenMP, 26/26 tests).
- 0 misassemblies across all 12/12 synthetic stress benchmarks, 0 bytes on random noise, bit-exact determinism.
- Blind *S. aureus* Illumina N50 214.1 kb / 73 contigs / yak QV 59.8; diploid yeast HiFi N50 446.9 kb (within 4.7% of hifiasm); blind *E. coli* HiFi 3 contigs / N50 5.09 Mb at 2.1× less RAM than hifiasm.

## Known limitations in detail

Measured on v0.3.0 single-sample and v0.4.0 trio benchmarks.

### Real single-technology ONT

- *E. coli* R10.4 (ERR8958471): full 5.24 Mb chromosome recovered (5.98 Mb, 49 contigs, 16 misassemblies, QV 31.2; v0.2.0 gave 145 contigs, 10.79 Mb, 51 misassemblies). Flye: 2 contigs, QV 39.3; `hifiasm --ont`: 4 contigs, QV 38.5.
- *B. subtilis* ONT: 11 contigs, 4.24 Mb (1.02×), NGA50 3.21 Mb (Flye 2.16 Mb), 1 misassembly; Flye has higher N50 (4.14 vs 3.24 Mb) and QV (29.1 vs 26.4).
- Blind *S. aureus* ONT (DRR546397): 7 contigs, 2.96 Mb, 2.90 Mb N50, QV 19.6, matching Flye (2.90 Mb, QV 19.4) in half the runtime.
- High-error older ONT chemistry or highly chimeric libraries can still show 1.3×–3.4× duplication on uncollapsed repeat bubbles (an earlier SRR37684257 run emitted 10.0 Mb for a 2.9 Mb genome).

### Real HiFi

- Diploid yeast: 433.2 kb N50, yak QV 49.0, 191 contigs (v0.2.0: 446.9 kb, 168 contigs; reference NGA50 291 → 292 kb) vs hifiasm (dip) 468.9 kb, 57.4, 116 contigs; 4.3× more contiguous than Flye (76.1 kb).
- *E. coli* HiFi: matches hifiasm and Flye at 4.70 Mb N50 with 7 contigs (yak QV 57.4 vs ∞). Blind *E. coli* HiFi (ERR13744133): 7 contigs, N50 2.86 Mb, yak QV 62.8 vs 3 contigs, 5.04 Mb, ∞.

### Short reads

- Yeast PE: N50 46.8 kb with 7 misassemblies beats MEGAHIT (35.7 kb, 32) and runs 3.2× faster than SPAdes (72.4 kb N50).
- *B. subtilis* PE: matches MEGAHIT NGA50 (45.0 vs 45.9 kb) with 2.7× fewer contigs, trailing on raw N50 (122.2 vs 146.7 kb).
- Blind *S. aureus* PE (DRR250750): 209.7 kb N50 (3.4× MEGAHIT; within 7% of SPAdes' 225.6 kb in 6.1× less time and 3.3× less RAM).
- Intermediate-heterozygosity diploids (~0.5%–1.5%, or 2% at 15×/hap, short 250 bp inserts, or single-end) sit in the insert-span phasing transition (N50 ~0.6–14 kb).
- Minor strains below 20% relative abundance within 12% divergence are merged by the 20% bubble rule.
- Short-read circular replicons keep their (k − 1) terminal wrap overlap in FASTA and report `n_circular: 0`.
- Deep noisy regimes (3,000×–10,000× at 1%–2% errors) can keep 2–6 short residual error contigs beside the full genome.

### Scale and memory

- Largest genome benchmarked: 12 Mb (*S. cerevisiae*). 5 Mb bacterial HiFi needs ~10 GiB RAM. 3.1 Gb diploid human assembly needs external-memory sharded indexing, which the in-memory engine does not yet have.

### Edge trade-offs

- An earlier three-isolate check (DRR250738, DRR546376, ERR13744128) was downloaded before the final v0.3.0 freeze and replaced by the post-freeze holdouts in the README (the frozen engine gives 9 contigs / 2.94 Mb on DRR546376 ONT and 6 contigs / 4.77 Mb N50 on ERR13744128 HiFi).
- A diploid chain whose heterozygous bubbles span < 2% of its length is emitted as one copy (seen only on *E. coli* ONT among tested genomes).
- A replicon below ~3× beside a 60× replicon loses coverage (2× beside 60×: 87% → 67%; ≥ 3× stays within 2 points). An 8× minor strain beside a 60× strain at 1% divergence drops 68% → 52%.
- Tetraploid HiFi: 98.4% mean (96.0% min) hap-mer completeness with 0 misassemblies (NGA50 95.2 kb) vs hifiasm 238 kb.
- Unwritable `--gfa` or `--stats` paths warn without failing; truncated plain FASTQ is parsed up to the last complete record (truncated `.gz` exits with code 2); single-read inputs give an empty FASTA with exit code 0.

### Trio and duo phasing

- Trio and duo phasing need a long-read proband (a short-read child with parents exits with code 2) and parental 31-mer depth of ~6×/hap (weighted median ≥ 12). Shallow (≤ 5×/hap), grossly unrelated, wrong-locus, empty, missing, or corrupt parental files exit with code 2.
- An unrelated parent of the same species can still pass the 0.5% identity check and give an unbalanced or empty haplotype file; duo mode does not check parental identity.
- BAM/uBAM input supports long reads only (short-read BAM exits with code 2).
- chr20:10–15 Mb: full trio is close to hifiasm on Hamming error (1.26% / 1.62% vs 1.20% / 0.90%) in 1 + 1 contigs (5.05 / 5.06 Mb), but trails on switch rate (1.48% / 1.19% vs 0.38% / 0.47%) and runtime. CMRG: 7.53% / 1.22% Hamming (1.69 / 1.65 Mb).
- At 0.05% heterozygosity, full-trio separation depends on the seed and homozygous gap lengths. Noisy ~5%-error ONT-like children can emit 23%–101% extra sequence with partial mixing; full trio is recommended for HiFi-accuracy children.
- Duo mode is experimental: clean on 3 of 6 uniform 0.10% families; other runs emit 81%–97% or up to 1.5× sequence. On real human regions it can lose sequence (mother-only on chr20:10–15 Mb emits 6.44 Mb of 10.1 Mb) or emit excess (> 1.0× to 1.5×) with higher error.
- `--out-hap1` / `--out-hap2` without parents on short reads 2-colors contigs by homology, without long-range linkage.
