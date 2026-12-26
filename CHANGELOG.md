# Changelog

All notable changes to CARINA. Numbers come from the README and release notes of each version.

## v1.0.0 (2026-12-25)

### Major Highlights
- **Unified single-binary, zero-switch genome assembly engine:** One default command automatically routes paired-end Illumina short reads, high-accuracy PacBio HiFi and R10.4.1 ONT reads, noisy ONT reads, and mixed short+long hybrid inputs without technology flags or genome-size switches.
- **Full 3.1-Gb human HG002 diploid WGS:** 2.02 h and 64.9 GiB RAM for real HG003/HG004 parental Trio (4.27x faster and 1.82x lower RAM than hifiasm, exact T2T reference QV 59.9 / 60.3, 3.66x lower switch error, 2.4x to 12x fewer structural errors); 1.81 h and 66.2 GiB for HiFi-only with both haplotypes above QV 60.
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
- **Chromosome-scale and 5-Mb wins:** 5-Mb HG002 chr20:10–15 Mb Trio resolves into 2 end-to-end contigs (1 per haplotype, 5.05 / 5.05 Mb, Hap1 0.00% switch / 0.00% Hamming / QV_adj 58.40) in 49.2 s. Full chr20 Trio (66.5 Mb) NGA50 jumps 2.25× / 3.35× to 22.83 / 26.52 Mb (exceeding hifiasm 0.25.0 on Hap2 at 25.21 Mb) with 0 / 0 splits ≥ 10 kb, QV_adj 55.56 / 56.65, in 4.06 min and 9.16 GB RAM; full chr20 HiFi-only N50 rises to 310.3 / 235.0 kb (QV_adj 52.68 / 53.59). Sealed blind chr1 Trio (248 Mb) NGA50 jumps to 40.50 / 11.75 Mb (N50 14.98 / 10.25 Mb, max 42.98 / 40.56 Mb, QV_adj 67.47 / 57.60, 14.7 min, 29.1 GB RAM).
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
