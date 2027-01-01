# CARINA Fixed C++ Constant Inventory

Mechanically generated from `src/carina/cpp/` at `v1.7.0` (`345` `constexpr` constants). None depends on a dataset. Rows marked `CLIFF/HEURISTIC` are thresholds or scales that are not derived. Rows that say so were swept at half and double their value; the others were not.

| Location | Symbol | Value | Class | Role |
|---|---|---|---|---|
| `src/carina/cpp/include/carina/allelic_contigs.hpp:19` | `k` | `31` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/allelic_contigs.hpp:20` | `mask` | `(1ULL << (2 * k)) - 1ULL` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:115` | `kBestQuality` | `3u` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:143` | `kStreamStoreBytes` | `(size_t{4} << 30)` | HARMLESS_FLAT | 4 GiB .2bit (~16 Gb reads): zero overhead below; drops RssFile ~0 on 3.1 |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:367` | `LUT` | `{'A', 'C', 'G', 'T'}` | INFRA/STRUCTURAL | 2-bit code to base |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:387` | `CLUT` | `{'T', 'G', 'C', 'A'}` | INFRA/STRUCTURAL | 2-bit code to complement |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:670` | `kLongRead` | `605, kShortRead = 50` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:710` | `kBatchBases` | `64 << 20` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:761` | `FAST_BITS` | `16` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:762` | `FAST_BKTS` | `1ULL << FAST_BITS` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:763` | `FAST_MASK` | `FAST_BKTS - 1ULL` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:838` | `kMaxYakLoadThreads` | `64` | INFRA/STRUCTURAL | bounds concurrent per-bucket sort buffers (~42 MB/thread) on wide nodes |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:950` | `HIST_MAX` | `4096` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1082` | `HIST_MAX` | `4096` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1248` | `kShards` | `256` | INFRA/STRUCTURAL | by the last bits of the hash |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1284` | `kMost` | `4096` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1459` | `kRing` | `32` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1526` | `kRing` | `32` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:69` | `BASE_N` | `4` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:82` | `LUT` | `{'A', 'C', 'G', 'T', 'N'}` | INFRA/STRUCTURAL | 2-bit code to base |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:331` | `N_SHARDS` | `256` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:332` | `EMPTY_SLOT` | `0xFFFFFFFFU` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:433` | `K0` | `21` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:434` | `N_SHARDS` | `256` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:438` | `SHARDS_PER_PASS` | `32` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:439` | `MAX_HIST` | `4096` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:639` | `N_SHARDS` | `256` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:662` | `SHARDS_PER_PASS` | `32` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1064` | `N_SHARDS` | `SolidKmerTable<NW>::N_SHARDS` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1369` | `N_SHARDS` | `SolidKmerTable<NW>::N_SHARDS` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1406` | `SHARDS_PER_PASS` | `32` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2088` | `N_SHARDS` | `256` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2423` | `MAX_TANDEM_SPAN` | `800` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2458` | `N_SH` | `64` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2821` | `kNone` | `0xFFFFFFFFU` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3489` | `kd` | `31u` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3490` | `km` | `(1ULL << 62) - 1ULL` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4195` | `VCAP` | `32768` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4362` | `K_END` | `21` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4881` | `kd` | `31u` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4882` | `km` | `(1ULL << 62) - 1ULL` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4925` | `kd` | `31u` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4926` | `km` | `(1ULL << 62) - 1ULL` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:5032` | `k` | `31` | HARMLESS_FLAT | word length |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:5033` | `all` | `(1ULL << (2 * k)) - 1ULL, kTable = 1ULL << 26` | INFRA/STRUCTURAL | mask and table size of a word table |
| `src/carina/cpp/include/carina/common.hpp:154` | `width` | `std::numeric_limits<uint64_t>::digits` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/common.hpp:155` | `header` | `sizeof(uint64_t) + sizeof(uint32_t)` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/common.hpp:453` | `MAX_RAW_EXP` | `64` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/common.hpp:545` | `block` | `16` | HARMLESS_FLAT | one 16-byte base vector |
| `src/carina/cpp/include/carina/packed_runs.hpp:18` | `kRunLimit` | `65000u` | INFRA/STRUCTURAL | longest stored homopolymer run; longer ones are split |
| `src/carina/cpp/include/carina/packed_runs.hpp:54` | `run_bytes` | `make_run_bytes<Reverse>()` | INFRA/STRUCTURAL | lookup table |
| `src/carina/cpp/include/carina/packed_runs.hpp:86` | `select_runs` | `{}` | INFRA/STRUCTURAL | lookup table |
| `src/carina/cpp/include/carina/packed_runs.hpp:163` | `slack` | `64` | HARMLESS_FLAT | full-block stores |
| `src/carina/cpp/include/carina/parent_markers.hpp:19` | `bits` | `std::numeric_limits<Word>::digits` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/alignment.hpp:134` | `MIS` | `-8` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/alignment.hpp:135` | `GO` | `-10` | HARMLESS_FLAT | first gap base cost |
| `src/carina/cpp/include/carina/v10/alignment.hpp:136` | `GE` | `-2` | HARMLESS_FLAT | each additional gap base cost |
| `src/carina/cpp/include/carina/v10/alignment.hpp:241` | `step` | `2 - PolGotohScratch::GE` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/alignment.hpp:242` | `open` | `PolGotohScratch::GE - PolGotohScratch::GO` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/alignment.hpp:276` | `NEG` | `-100000000` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/alignment.hpp:408` | `kTwoGapThresh` | `2 * ((PolGotohScratch::GE - PolGotohScratch::GO) + (2 - PolGotohScratch::GE))` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/alignment.hpp:451` | `kMatchSc` | `4` | DERIVED | score of a seed in a chain; the gap penalty is what the aligner itself takes for a gap |
| `src/carina/cpp/include/carina/v10/alignment.hpp:452` | `kGapOpen` | `PolGotohScratch::GE - PolGotohScratch::GO` | DERIVED | the aligner's own price |
| `src/carina/cpp/include/carina/v10/alignment.hpp:453` | `kGapStep` | `-PolGotohScratch::GE` | DERIVED | the aligner's own price |
| `src/carina/cpp/include/carina/v10/checkpoint.hpp:20` | `kMagicEC` | `0x31504B43414E5243ULL` | INFRA/STRUCTURAL | "CRNACKP1" |
| `src/carina/cpp/include/carina/v10/checkpoint.hpp:21` | `kMagicOVL` | `0x314C564F414E5243ULL` | INFRA/STRUCTURAL | "CRNAOVL1" |
| `src/carina/cpp/include/carina/v10/checkpoint.hpp:22` | `kVersion` | `2u` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/contact_information.hpp:158` | `inf` | `std::numeric_limits<uint64_t>::max()` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:89` | `kScaleStep` | `8` | HARMLESS_FLAT | runtime only: epsilon divisor per phase |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:223` | `kNat` | `67108864.0` | HARMLESS_FLAT | fixed-point resolution of one nat (2^26) |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:224` | `kFar` | `Wide(1) << 120` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:359` | `kDialCap` | `2048u` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:846` | `kAny` | `1 << 30` | HARMLESS_FLAT | walks that may use an overlap, or start or end somewhere |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:880` | `kTieMask` | `65535` | INFRA/STRUCTURAL | ties are broken below 0.001 nat |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:925` | `kNoLimit` | `1 << 24` | HARMLESS_FLAT | more than any genome repeats a sequence; keeps sums in range |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1240` | `kShortest` | `1e-6` | DERIVED | a unitig is longer than its overlaps; guards the logarithm only |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1241` | `kApart` | `1, kInStep = 2` | HARMLESS_FLAT | chimeras: do the two unitigs they connect share sequence at that place? |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1370` | `kSame` | `1.0 / 64.0` | HARMLESS_FLAT | of a read length: ways that arrive so close to each other are one |
| `src/carina/cpp/include/carina/v10/depth_field.hpp:90` | `kParts` | `256.0` | HARMLESS_FLAT | resolution of the coverage gradient, parts per piece; swept x0.5/x2: same contigs on six saved graphs |
| `src/carina/cpp/include/carina/v10/depth_field.hpp:131` | `kFine` | `64.0` | HARMLESS_FLAT | resolution of the levels a coverage gradient is told from, levels per factor e; swept x0.5/x2: same contigs on five saved graphs |
| `src/carina/cpp/include/carina/v10/depth_field.hpp:160` | `kHopeless` | `32.0` | HARMLESS_FLAT | nats at which a level is no longer followed; swept x0.5/x2: same contigs on six saved graphs |
| `src/carina/cpp/include/carina/v10/depth_field.hpp:165` | `kNothing` | `0.01` | HARMLESS_FLAT | nats by which two levels are the same; swept x0.5/x2: same contigs on six saved graphs |
| `src/carina/cpp/include/carina/v10/depth_field.hpp:299` | `kSixteenth` | `16, kLeast = -32, kMost = 4` | HARMLESS_FLAT | grid of the rates tried: 16 per factor e |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:13` | `width` | `64` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:44` | `block` | `sizeof(Word)` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:143` | `block` | `6` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:144` | `mask` | `(1 << block) - 1` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:26` | `IO_BUF_BYTES` | `1u << 20` | INFRA/STRUCTURAL | 1 MiB stdio buffer for streaming I/O |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:27` | `FASTA_LINE_WIDTH` | `80u` | HARMLESS_FLAT | Standard 80-column FASTA wrap width |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:36` | `kWindow` | `32768` | INFRA/STRUCTURAL | how far back a reference reaches |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:84` | `kAtOnce` | `(size_t)1 << 20` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:186` | `kLong` | `0xFF` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:198` | `kOrder` | `{16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15}` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:262` | `kLength` | `{3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258}` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:263` | `kLengthBits` | `{0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0}` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:264` | `kDistance` | `{1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577}` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:265` | `kDistanceBits` | `{0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13}` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:280` | `kAtOnce` | `1 << 16` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:399` | `kNone` | `std::numeric_limits<uint64_t>::max()` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:400` | `kThreads` | `32` | HARMLESS_FLAT | more than so many unpack faster than one can read what they give |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:32` | `kTipMargin` | `40` | HARMLESS_FLAT | runs at either end of an alignment that do not count (as many as the ext |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:33` | `kMinReads` | `6` | INFRA/STRUCTURAL | over a place at which copies are told apart |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:46` | `kWeightScale` | `1ULL << 24` | HARMLESS_FLAT | fixed-point 1/occ scale |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:95` | `kBkt` | `256` | INFRA/STRUCTURAL | radix partition buckets (fits in L1) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:312` | `kBlock` | `32` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:364` | `kXdrop` | `54` | HARMLESS_FLAT | an alignment ends where it loses more points |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:373` | `kSure` | `64` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:486` | `kSettleMaxD` | `24` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:491` | `kStrideS` | `2 * kSettleMaxD + 6` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:688` | `kMaxBand` | `128` | INFRA/STRUCTURAL | max DP half-band width (matches caller cap) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:692` | `kFastMaxD` | `48` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:695` | `kStride` | `2 * kFastMaxD + 6` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:825` | `kMaxDpChunk` | `1200` | INFRA/STRUCTURAL | per-step banded X-drop extension window |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:826` | `kBand` | `36` | HARMLESS_FLAT | X-drop half-band width |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:925` | `kMaxChainGap` | `12000` | INFRA/STRUCTURAL | max span between consecutive PSV anchors |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1022` | `kLookback` | `32` | HARMLESS_FLAT | anchor chaining DP lookback window |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1242` | `kNoBase` | `255u` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1258` | `kLength` | `4u` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1497` | `kStride` | `256` | INFRA/STRUCTURAL | of the places taken for that |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1512` | `kNoBase` | `InfoSiteScratch::kNoBase` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2063` | `kTileSize` | `2000` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2068` | `kEnough` | `24` | CLIFF/HEURISTIC | fewest partners of a read in the first round of noisy reads; swept x0.5/x2 on two PacBio CLR, one ONT, one HiFi genome: same contigs, chromosome within 10 bases |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2090` | `kBatchReads` | `16384u` | HARMLESS_FLAT | deterministic bounded-RAM output batch |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2125` | `kLearnRuns` | `1ULL << 20` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2128` | `kLearnErrors` | `(double)(1ULL << 17), kLeastErrors = (double)(1ULL << 12)` | HARMLESS_FLAT | errors from which the laws of errors are learned; swept x0.5/x2: same contigs on four genomes |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2164` | `kLearnChunks` | `256u` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2351` | `kShortest` | `350` | HARMLESS_FLAT | runs of an alignment |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:82` | `kMinK` | `15` | INFRA/STRUCTURAL | minimum odd K for unique short-read anchoring |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:83` | `kSurvLogBudget` | `0.75` | DERIVED | -ln(exp(-0.75)) survival budget across a K-mer |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:84` | `kEpsFloor` | `1e-6` | HARMLESS_FLAT | numerical floor preventing division by zero |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:97` | `kRefCorpusBases` | `10000000ULL` | HARMLESS_FLAT | 10 Mb RLE corpus scale anchor |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:98` | `kMinW` | `17` | INFRA/STRUCTURAL | dense window for small corpora |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:99` | `kMaxW` | `71` | INFRA/STRUCTURAL | compact window ceiling for 3.1 Gb WGS |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:100` | `kWSlope` | `13.0` | HARMLESS_FLAT | window growth per decade of corpus size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:101` | `kErrWBudget` | `0.45` | HARMLESS_FLAT | inverse-error window scale for noisy reads |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:102` | `kDensest` | `3` | HARMLESS_FLAT | least window of seeds; swept x0.5/x2: same contigs on four genomes, bit-exact |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:132` | `kBlockSlots` | `32` | INFRA/STRUCTURAL | 32 * 2 bytes = 64-byte cache line |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:133` | `kSlotMask` | `kBlockSlots - 1` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:150` | `kSatMax` | `65535u` | HARMLESS_FLAT | uint16_t saturation sentinel |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:163` | `kMinBlocks` | `4096` | INFRA/STRUCTURAL | 256 KB minimum sketch size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:365` | `kExactCutoff` | `50000000ULL` | HARMLESS_FLAT | exact every-k-mer sketch below 50 Mb RLE |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:388` | `N_SHARDS` | `64` | INFRA/STRUCTURAL | 64 parallel disk-spilled index shards |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:389` | `N_SUB_BITS` | `12` | INFRA/STRUCTURAL | 4096 radix buckets per shard for O(1) lookup |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:390` | `N_SUB` | `1ULL << N_SUB_BITS` | HARMLESS_FLAT | radix sub-bucket count (2^N_SUB_BITS) |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:602` | `batch_size` | `64` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:647` | `kStackCap` | `132` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:769` | `kHistLen` | `65536` | INFRA/STRUCTURAL | matches full uint16_t CMS counter range |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:874` | `kFlushBuf` | `2048` | INFRA/STRUCTURAL | per-shard write batch buffer size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:925` | `kMinLowCopyOcc` | `4ULL` | INFRA/STRUCTURAL | ignore occ=2..3 shared random error k-mers on ultra-deep replicons |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:926` | `kLowCopyFracDen` | `16ULL` | HARMLESS_FLAT | <1/16 (6.25%) solid occ>=4 low-copy seeds (ignores ~3% 1-SNP error clust |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:949` | `kRadix` | `256` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:1125` | `kPiece` | `1 << 20` | DERIVED | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:70` | `kCgroupUnlimitedSentinel` | `1ULL << 60` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:215` | `kSpecK` | `21` | HARMLESS_FLAT | canonical HPC k-mer length (42 bits) |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:216` | `kMinLongReadBp` | `605u` | INFRA/STRUCTURAL | minimum contiguous ACGT span for long-read routing |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:217` | `kMinLongReadRle` | `250u` | INFRA/STRUCTURAL | minimum RLE length matching v10 read floor |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:218` | `kSpecMask` | `(1ULL << 42) - 1ULL` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:219` | `kSubsampleMask` | `255ULL` | INFRA/STRUCTURAL | default deterministic 1/256 hash subsample |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:220` | `kFlushRawCount` | `1ULL << 22` | HARMLESS_FLAT | initial flush threshold (4M occs = 32 MiB) |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:221` | `kMinModeCov` | `4` | INFRA/STRUCTURAL | skip c <= 3 error tail when finding solid peak |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:222` | `kMinSampUniq` | `16ULL` | INFRA/STRUCTURAL | min distinct sampled k-mers before fallback |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:223` | `kTinyStoreRle` | `65536ULL` | HARMLESS_FLAT | use exact stride=1 below 64k RLE tokens |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:224` | `kTinyRetryRle` | `1000000ULL` | HARMLESS_FLAT | retry exact stride=1 if <16 distinct under 1M RLE |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:225` | `kMinEpsHpc` | `1e-5` | INFRA/STRUCTURAL | numeric lower bound matching polish.hpp |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:226` | `kMaxEpsHpc` | `0.25` | INFRA/STRUCTURAL | numeric upper bound matching polish.hpp |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:227` | `kDefaultEpsHpc` | `0.004` | HARMLESS_FLAT | fallback when spectrum has < kMinSampUniq keys |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:228` | `kNoPeakEpsHpc` | `0.05` | HARMLESS_FLAT | fallback when no solid peak exists at c >= 4 |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:229` | `kMaxSpecThreads` | `32` | INFRA/STRUCTURAL | cap parallel spectrum workers (~1 GiB peak raw buffers) |
| `src/carina/cpp/include/carina/v10/length_law.hpp:15` | `kRepeats` | `5` | HARMLESS_FLAT | classes of places by the tandem repeat there: none of 8 runs or more, of |
| `src/carina/cpp/include/carina/v10/length_law.hpp:16` | `kSteps` | `8` | HARMLESS_FLAT | classes of steps: 1 run, 2 or 3, 4 to 7, and so on |
| `src/carina/cpp/include/carina/v10/length_places.hpp:28` | `kRepeats` | `LengthLaws::kRepeats` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/length_places.hpp:29` | `kSteps` | `LengthLaws::kSteps` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:316` | `kResidAlpha` | `0.05` | DERIVED | residual-error tail threshold for exact 0-mismatch check |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:317` | `kProtTol` | `60` | HARMLESS_FLAT | protrusion tolerance (RLE tokens) for containment |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:319` | `kMatchLlr` | `0.788` | DERIVED | log(0.99 / 0.45) GC-skew-safe RLE match log-odds |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:320` | `kDiffLlr` | `1.609` | DERIVED | -log(0.20) mismatch/indel penalty |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:356` | `kRejected` | `1, kAlong = 2` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:380` | `kOvlShards` | `64` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:420` | `kFlushVote` | `4096, kFlushCont = 2048, kFlushDov = 2048, kFlushList = 8192` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1206` | `kDiagMaxContRescuePasses` | `64` | HARMLESS_FLAT | diagnostic guard only; breaks on n_new == 0 |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1277` | `kSpanTriFuzz` | `16` | DERIVED | RLE end-clip slack (<< 171 bp alpha-sat monomer ~128 RLE) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:116` | `kOneMinusEps` | `1.0 - 1e-6` | DERIVED | numerical guard preventing log(0) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:254` | `kFieldScale` | `16.0` | HARMLESS_FLAT | smooth saturation in nats (e^16 ~ 8.9e6 odds) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:255` | `kCouplingScale` | `16.0` | DERIVED | matches kFieldScale (~19-hop BP reach at \|b\| >= 8*ln(2)) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:355` | `kPottsMaxIters` | `192` | INFRA/STRUCTURAL | bound on message rounds; limits how far along a chain a belief reaches (3n and above) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:356` | `kPottsSettled` | `1e-6` | INFRA/STRUCTURAL | numerical convergence of messages, in nats |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:357` | `kPottsCouplingNats` | `12.0` | CLIFF/HEURISTIC | smooth saturation of one coupling, in nats (3n and above); not swept |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:358` | `kPottsFieldNats` | `1e-6` | INFRA/STRUCTURAL | numerical zero for outside evidence, in nats |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:465` | `kGaugePin` | `10.0` | DERIVED | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:480` | `kDamp` | `0.5` | DERIVED | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/polish.hpp:59` | `kLocK` | `19` | HARMLESS_FLAT | exact local seed length (38 bits) |
| `src/carina/cpp/include/carina/v10/polish.hpp:67` | `kStep` | `7` | HARMLESS_FLAT | sparse local sampling stride inside anchored window |
| `src/carina/cpp/include/carina/v10/polish.hpp:96` | `kPolShards` | `32` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/polish.hpp:362` | `kWUnit` | `16u` | HARMLESS_FLAT | a vote in fixed point |
| `src/carina/cpp/include/carina/v10/polish.hpp:363` | `kMaxInsRle` | `128u` | INFRA/STRUCTURAL | max inserted RLE token length |
| `src/carina/cpp/include/carina/v10/polish.hpp:364` | `kEnough` | `kConsensus * kWUnit` | HARMLESS_FLAT | so many reads at least must show a change |
| `src/carina/cpp/include/carina/v10/polish.hpp:365` | `kConfirmed` | `2u` | HARMLESS_FLAT | a read, and another one that confirms it: so many must show the end of a |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp:19` | `kVoteTile` | `uint32_t{1} << std::numeric_limits<uint16_t>::digits` | INFRA/STRUCTURAL | storage tile of a 16-bit token index |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp:20` | `kCovShift` | `4u` | INFRA/STRUCTURAL | coverage bins of 16 bases divide a vote tile exactly |
| `src/carina/cpp/include/carina/v10/read_breaks.hpp:109` | `kOctaves` | `32` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:22` | `word_length` | `31` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:31` | `kmask` | `(uint64_t{1} << (2 * word_length)) - 1` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:32` | `top` | `2 * (word_length - 1)` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:79` | `k` | `word_length` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:115` | `kOffs` | `{0u, 8u, 16u, 24u, 31u, 62u, 93u, 124u}` | INFRA/STRUCTURAL | probe offsets of an exact comparison |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:163` | `shard_bits` | `6` | INFRA/STRUCTURAL | one shard per bit of a machine word |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:164` | `shards` | `size_t{1} << shard_bits` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:165` | `width` | `64 - shard_bits` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:166` | `shard_mask` | `(uint64_t{1} << width) - 1` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:171` | `per_line` | `64 / sizeof(uint64_t)` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:176` | `bytes_per_entry` | `sizeof(uint64_t) + 2 * sizeof(Group) / per_line` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:182` | `alone` | `uint64_t{1} << 63` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:247` | `kBfWords` | `size_t{1} << 20` | INFRA/STRUCTURAL | 8 MiB min (3-bit register-blocked L3 filter, grows dynamically to 1 GiB) |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:248` | `kMaxBfWords` | `size_t{1} << 27` | INFRA/STRUCTURAL | 1 GiB max (un-saturated on 3.1-Gb WGS tiles) |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:299` | `kmask` | `(uint64_t{1} << (2 * word_length)) - 1` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:300` | `top` | `2 * (word_length - 1)` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:384` | `starts` | `size_t{1} << 7` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:423` | `kmask` | `(uint64_t{1} << (2 * word_length)) - 1` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:424` | `top` | `2 * (word_length - 1)` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:216` | `kWitness` | `31` | HARMLESS_FLAT | reads confirm a sequence by words of so many bases |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:221` | `kMask` | `(1ULL << (2 * kWitness)) - 1ULL` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:240` | `kK` | `kWitness` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:243` | `kPiece` | `1 << 20` | DERIVED | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:506` | `kBloomMaxReadRle` | `32768` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:523` | `kPlaceBloomWords` | `1u << 18` | INFRA/STRUCTURAL | 262,144 uint64_t = 2 MiB |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:524` | `kPlaceBloomMask` | `(uint64_t)(kPlaceBloomWords - 1u)` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:549` | `kCircBloomWords` | `1u << 15` | INFRA/STRUCTURAL | 256 KiB L2-resident filter (0 FN) |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:550` | `kCircBloomMask` | `(uint64_t)(kCircBloomWords - 1u)` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:32` | `kBeside` | `3` | INFRA/STRUCTURAL | bases on either side that matter |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:33` | `kBases` | `1u << (2 * (2 * kBeside + 1)), kGaps = 1u << (2 * 2 * kBeside)` | INFRA/STRUCTURAL | contexts of a base, and of a gap |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:34` | `kLost` | `4` | HARMLESS_FLAT | after the four bases it is read as |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:40` | `kUnit` | `1048576.0` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:219` | `kAtOnce` | `8` | INFRA/STRUCTURAL | SIMD lanes |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:291` | `kWide` | `32` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:309` | `kLanes` | `kAtOnce, kVec = 4` | INFRA/STRUCTURAL | SIMD lanes |
| `src/carina/cpp/include/carina/v10/read_placements.hpp:26` | `kOtherBase` | `5.0f` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_placements.hpp:65` | `kFurther` | `0.25f` | HARMLESS_FLAT | nats for every other one |
| `src/carina/cpp/include/carina/v10/read_sources.hpp:41` | `kBatchBases` | `64 << 20` | INFRA/STRUCTURAL | batch size |
| `src/carina/cpp/include/carina/v10/read_sources.hpp:110` | `kWord` | `21` | HARMLESS_FLAT | word by which read files are told apart; not swept |
| `src/carina/cpp/include/carina/v10/read_sources.hpp:185` | `all` | `(1ULL << (2 * kWord)) - 1ULL` | INFRA/STRUCTURAL | mask |
| `src/carina/cpp/include/carina/v10/read_support.hpp:30` | `kWordsPerBlock` | `8` | INFRA/STRUCTURAL | 8 * 8 bytes = 64-byte cache line (256 2-bit slots) |
| `src/carina/cpp/include/carina/v10/read_support.hpp:31` | `kSlotsPerBlock` | `256u` | INFRA/STRUCTURAL | 2-bit counters per cache line |
| `src/carina/cpp/include/carina/v10/read_support.hpp:43` | `kMinBlocks` | `16384` | INFRA/STRUCTURAL | 1 MiB minimum filter size |
| `src/carina/cpp/include/carina/v10/read_support.hpp:142` | `kK` | `31` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_support.hpp:143` | `kMask` | `(1ULL << (2 * kK)) - 1ULL` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_support.hpp:144` | `kMostWords` | `1ULL << 22` | HARMLESS_FLAT | sample size; not swept |
| `src/carina/cpp/include/carina/v10/read_support.hpp:145` | `kReads` | `4096` | HARMLESS_FLAT | sample size; not swept |
| `src/carina/cpp/include/carina/v10/read_support.hpp:187` | `kK` | `31` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_support.hpp:188` | `kMask` | `(1ULL << 62) - 1ULL` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/read_support.hpp:189` | `kMaxBytes` | `(size_t)8ULL << 30` | INFRA/STRUCTURAL | memory ceiling for multi-gigabase genomes |
| `src/carina/cpp/include/carina/v10/read_support.hpp:206` | `batch` | `64` | HARMLESS_FLAT | 512 bytes of thread-local staging |
| `src/carina/cpp/include/carina/v10/read_support.hpp:216` | `width` | `detail::BlockedCbf2::kWordsPerBlock` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/run_length.hpp:22` | `kPairs` | `2` | HARMLESS_FLAT | A or T, C or G |
| `src/carina/cpp/include/carina/v10/run_length.hpp:23` | `kRows` | `256` | HARMLESS_FLAT | lengths from here on share their frequencies |
| `src/carina/cpp/include/carina/v10/run_length.hpp:24` | `kShift` | `63` | INFRA/STRUCTURAL | larger differences count as this one |
| `src/carina/cpp/include/carina/v10/run_length.hpp:25` | `kCols` | `2 * kShift + 1` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/run_length.hpp:26` | `kRead` | `16u` | HARMLESS_FLAT | votes come in sixteenths of a read |
| `src/carina/cpp/include/carina/v10/run_length.hpp:50` | `kUnit` | `1048576.0` | HARMLESS_FLAT | one nat in fixed point: sums do not depend on their order |
| `src/carina/cpp/include/carina/v10/run_length.hpp:113` | `kBlock` | `1ULL << 16` | HARMLESS_FLAT | runs that one thread takes at a time |
| `src/carina/cpp/include/carina/v10/same_place.hpp:105` | `kUnits` | `4096.0` | HARMLESS_FLAT | of one nat: sums of whole numbers do not depend on their order |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:107` | `kLongest` | `48` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:128` | `kDec` | `{'A', 'C', 'G', 'T'}` | INFRA/STRUCTURAL | 2-bit code to base |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:224` | `kKinds` | `2` | HARMLESS_FLAT | long reads and short ones |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:296` | `kDetBlocks` | `64u` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:297` | `kRcWinCap` | `Difference::kLongest + 2u * (size_t)ReadErrors::kBeside + 16u` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:298` | `kRcSvCap` | `Difference::kLongest + 16u` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:543` | `kLlrScale` | `1048576.0` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:671` | `kLlrScaleF` | `1048576.0` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:919` | `kStray` | `1e-3` | HARMLESS_FLAT | of the reads one in so many is not from here, and shows anything |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:920` | `kMostVersions` | `8` | INFRA/STRUCTURAL | of every kind of reads, beside the present one |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:1198` | `kWhole` | `16` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:1429` | `kBeside` | `3` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:1696` | `kDiffSlices` | `64u` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/site_company.hpp:83` | `kLane` | `256` | INFRA/STRUCTURAL | tile of a bit matrix |
| `src/carina/cpp/include/carina/v10/site_company.hpp:91` | `kMany` | `8` | HARMLESS_FLAT | counts are kept exactly up to this; not swept |
| `src/carina/cpp/include/carina/v10/site_law.hpp:60` | `kMostNats` | `99` | HARMLESS_FLAT | more evidence tells no more |
| `src/carina/cpp/include/carina/v10/site_law.hpp:66` | `kRuns` | `32` | HARMLESS_FLAT | longer ones count as these |
| `src/carina/cpp/include/carina/v10/site_law.hpp:67` | `kKinds` | `2 * (size_t)kRuns` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/site_law.hpp:234` | `kLn2` | `0.69314718055994530942, kLn8 = 3.0 * kLn2` | DERIVED | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/site_law.hpp:240` | `kFewest` | `16` | HARMLESS_FLAT | table size; not swept |
| `src/carina/cpp/include/carina/v10/site_law.hpp:327` | `kFewReads` | `64` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/site_law.hpp:345` | `kOrders` | `5.0` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/site_law.hpp:453` | `kMostBeside` | `128` | INFRA/STRUCTURAL | table size |
| `src/carina/cpp/include/carina/v10/site_law.hpp:461` | `kEach` | `(size_t)kFewest + 1` | INFRA/STRUCTURAL | table size |
| `src/carina/cpp/include/carina/v10/splice_layout.hpp:143` | `kProbeLens` | `{49, 31, 19}` | HARMLESS_FLAT | descending exact anchor lengths |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:266` | `kHapmerStride` | `4.0` | INFRA/STRUCTURAL | matches step=4 in count_seq_dual |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:1149` | `kModalityShrink` | `64.0` | HARMLESS_FLAT | 4 * kCouplingScale; preserves exact 0.25*w on small weights |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:3253` | `kMaxPloidy` | `16` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:3373` | `kMinSharedKeys` | `8` | CLIFF/HEURISTIC | fewest shared unique minimizers that link two contigs as alleles (ploidy); not swept |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:3374` | `kKeysPerSharedKey` | `12` | CLIFF/HEURISTIC | at least 1/12 of the shorter contig's minimizers are shared (ploidy); not swept |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:3375` | `kLengthPerSharedSpan` | `2` | CLIFF/HEURISTIC | shared minimizers span at least 1/2 of the shorter contig (ploidy); not swept |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:4143` | `kTakenSlotNats` | `32.0` | CLIFF/HEURISTIC | nats against a haplotype that an allelic partner already has (3n and above); not swept |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:4150` | `kSlotTie` | `1e-6` | INFRA/STRUCTURAL | numerical tie between haplotype scores, then settled by length and index |
| `src/carina/cpp/include/carina/v10/types.hpp:113` | `kResidualEps` | `0.0005` | HARMLESS_FLAT | errors that correction left in the reads and the estimated rate does not |
| `src/carina/cpp/include/carina/v10/types.hpp:143` | `BIN_MAGIC` | `0x43563130u` | INFRA/STRUCTURAL | "CV10" |
| `src/carina/cpp/include/carina/v10/types.hpp:144` | `BIN_VERSION` | `6u` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/types.hpp:333` | `kConsensus` | `3u` | CLIFF/HEURISTIC | fewest reads that a consensus takes: of two that differ nothing tells which is wrong |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:43` | `GZ_BUF_BYTES` | `1u << 20` | INFRA/STRUCTURAL | 1 MiB zlib decompression buffer |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:44` | `LINE_BUF_BYTES` | `65536u` | INFRA/STRUCTURAL | 64 KiB gz_readline scratch buffer |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:49` | `UL_MIN_K` | `19` | HARMLESS_FLAT | Minimum odd HPC k-mer length for ONT error survival |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:50` | `UL_MAX_K` | `25` | HARMLESS_FLAT | Maximum odd HPC k-mer length (50-bit exact key) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:51` | `UL_MINIMIZER_W` | `23` | HARMLESS_FLAT | HPC winnowing window size (~2/(W+1) = 1/12 density) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:52` | `UL_SPACE_MULT` | `4ULL` | HARMLESS_FLAT | Collision-free ratio 2*3^(K-1) >= 4 * total_hpc_bp |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:53` | `UL_MAX_OCC` | `2u` | HARMLESS_FLAT | Keep unique (1n/2n) and sister-arm (2-copy) anchors only |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:54` | `UL_NUM_SHARDS` | `64u` | INFRA/STRUCTURAL | Parallel radix shards for minimizer index build |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:55` | `UL_BKT_BITS` | `10` | INFRA/STRUCTURAL | 1024 lookup buckets per shard (65536 total) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:56` | `UL_BKTS_PER_SHARD` | `1u << UL_BKT_BITS` | INFRA/STRUCTURAL | Derived power-of-two bucket count per shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:57` | `UL_SHARD_SHIFT` | `58` | INFRA/STRUCTURAL | Top 6 bits of 64-bit bijective hash select shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:58` | `UL_BKT_SHIFT` | `48` | INFRA/STRUCTURAL | Next 10 bits select bucket within shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:59` | `UL_CHAIN_LOOKBACK` | `64` | HARMLESS_FLAT | Predecessor window in collinear DP chaining |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:60` | `UL_MAX_GAP_HPC` | `12000` | HARMLESS_FLAT | Maximum HPC gap between chained minimizers |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:61` | `UL_MIN_DRIFT_HPC` | `256` | HARMLESS_FLAT | Minimum allowed \|dq - dt\| indel slack |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:62` | `UL_DRIFT_DENOM` | `4` | HARMLESS_FLAT | Fractional indel slack max(dq, dt) / 4 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:63` | `UL_GAP_PENALTY` | `1.0 / 16.0` | HARMLESS_FLAT | Linear drift penalty per HPC bp (exact power of two) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:64` | `UL_MIN_CHAIN_HITS` | `4` | HARMLESS_FLAT | Minimum collinear minimizers per anchored span |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:65` | `UL_MIN_SPAN_HPC` | `300` | HARMLESS_FLAT | Minimum HPC span length for an anchored unitig |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:66` | `UL_MIN_UNIQ_HITS` | `2` | HARMLESS_FLAT | Minimum unique (occ==1) minimizers to call an anchor |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:67` | `UL_DOM_MULT` | `3` | HARMLESS_FLAT | Strict dominance ratio best >= 3*second + 1 (matches Trio) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:68` | `UL_MAX_BRIDGE_HOPS` | `8` | HARMLESS_FLAT | Maximum consecutive 2n/repeat unitigs bridged per vote |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:69` | `UL_LINK_TOL_MIN_HPC` | `2048` | HARMLESS_FLAT | Minimum coordinate tolerance across a graph link |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:70` | `UL_LINK_TOL_DENOM` | `2` | HARMLESS_FLAT | Fractional tolerance (tail + head + ovl) / 2 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:71` | `UL_BATCH_READS` | `256u` | DERIVED | Max reads per parallel UL mapping batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:72` | `UL_BATCH_BASES` | `32u << 20` | HARMLESS_FLAT | Max bases (32 MiB) per parallel UL batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:75` | `HIC_K` | `31` | HARMLESS_FLAT | Exact 62-bit canonical k-mer length (zero collisions) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:76` | `HIC_K_MASK` | `(1ULL << (2 * HIC_K)) - 1ULL` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:77` | `HIC_K_SHIFT` | `(HIC_K - 1) * 2` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:78` | `HIC_BKT_BITS` | `16` | INFRA/STRUCTURAL | 65,536 sorted buckets matching TrioYakFilter layout |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:79` | `HIC_NUM_BKTS` | `1u << HIC_BKT_BITS` | INFRA/STRUCTURAL | Derived power-of-two total bucket count (2^16) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:80` | `HIC_BKT_MASK` | `HIC_NUM_BKTS - 1ULL` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:81` | `HIC_NUM_SHARDS` | `64u` | INFRA/STRUCTURAL | 64 parallel shards (1024 buckets per shard) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:82` | `HIC_SHARD_BKT_SHIFT` | `10` | INFRA/STRUCTURAL | bkt >> 10 -> shard in [0, 63] |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:83` | `HIC_SHARDS_PER_PASS` | `8u` | INFRA/STRUCTURAL | Bounds peak build RAM on multi-Gb diploid genomes |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:84` | `HIC_MULTIPASS_BP` | `500000000ULL` | HARMLESS_FLAT | Use 8-pass shard build above 500 Mb total unitigs |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:85` | `HIC_UNITIG_CHUNK_BP` | `1u << 20` | INFRA/STRUCTURAL | 1 MiB chunk size for parallel k-mer extraction |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:86` | `HIC_BATCH_PAIRS` | `16384u` | DERIVED | Read pairs per parallel Hi-C mapping batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:87` | `HIC_DOM_MIN` | `2` | HARMLESS_FLAT | Min best hits when competing unique unitig hits exist |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:88` | `HIC_DOM_MULT` | `3` | HARMLESS_FLAT | Strict dominance ratio best >= 3*second + 1 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:874` | `OWNER_BITS` | `64u - (2u * HIC_K - HIC_BKT_BITS)` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:875` | `OWNER_MASK` | `(uint32_t{1} << OWNER_BITS) - 1u` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1100` | `kMostPlaces` | `uint64_t{1} << 23` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1199` | `INVALID_PAIR` | `std::numeric_limits<uint64_t>::max()` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:18` | `kAnchor` | `2000` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:64` | `K` | `40` | HARMLESS_FLAT | Structural/algorithmic constant |
| `src/carina/cpp/src/main.cpp:136` | `kWord` | `31` | INFRA/STRUCTURAL | Structural/algorithmic constant |
| `src/carina/cpp/src/main.cpp:438` | `GEOM_SPAN_BP` | `carina_ext::kLongRead` | HARMLESS_FLAT | Structural/algorithmic constant |
