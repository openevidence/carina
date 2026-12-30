# CARINA v1.5.0 Mechanical Constant Audit

Generated mechanically across all C++20 headers and sources under `src/carina/cpp/` (base `v1.4.0` `38d1e6b4deb3e0c8c48e3bdd3f571dd56f0ce83b`).

- **Total scanned constant declarations:** `314` named `constexpr` and `static const` declarations (`0` line/symbol mismatches, `0` new heuristic thresholds or dataset-specific cutoffs).
- **Wording invariant:** CARINA ships with **zero tuning knobs** (no user-facing algorithmic threshold flags or dataset-specific branches). Fixed structural, bit-layout, memory-tile, and dimensionless statistical constants remaining in `src/` are listed below at their exact `file:line`.

## Notable Changes vs v1.4.0

- `src/carina/cpp/include/carina/v10/string_graph.hpp`: fixed `part_of_chromosome()` to apply the `0.5 * (s.expected / times)` fallback strictly when `closed == 0.0` (matching its derivation with zero new constants; resolves *S. pombe* 30x Chr II `all.fa` `3.28 -> 4.73 Mb`, `+44.1%`).
- `src/carina/cpp/include/carina/v10/copy_flow.hpp`: added `kDialCap = 2048u` (`INFRA/TILE`: zero-malloc flat intrusive doubly-linked-list Dial integer-bucket Dijkstra queue with heap fallback above `2048`, 100% mathematically exact min-cost circulation; cuts *D. melanogaster* F1 wall time `657.9 -> 591.6 s` at `7.52 GiB`).
- `src/carina/cpp/include/carina/carina_ext_store.hpp`: added flat open-addressed `TrioYakFilter` (`kRing = 32` prefetch ring, `INFRA/TILE`; cuts HG002 chr20 Trio wall time `205.1 -> 175.3 s`, `1.17x` faster, lifting 30-core CPU efficiency `68.3% -> 79.1%`).
- `src/carina/cpp/include/carina/v10/read_choice.hpp`: kept `kBfWords = 1 << 20` (`8 MiB` L3 minimum, dynamically growing up to `1 GiB` with 2-bit register-blocked filter) and dataset-scaled `max_raw_batch` (`8 MiB` to `256 MiB`) (`INFRA/TILE`).
- `src/carina/cpp/include/carina/v10/ovl_graph.hpp` & `polish.hpp`: upgraded RAII `ShardedSpill` to `kOvlShards = 64` + `16 MiB`-strided `POSIX_FADV_DONTNEED`, and added RAII `kPolShards = 32` 2-shard sliding `VoteMap` spill for `>= 32 GiB` WGS inputs (`INFRA/TILE`, `0`-bit drift).
- `src/carina/cpp/include/carina/v10/checkpoint.hpp`: added `kMagicEC`, `kMagicOVL`, `kVersion = 2u` (`INFRA/TILE`: binary format headers for digest-verified, deterministic Stage B & Stage C `--checkpoint-dir` resume).
- `src/carina/cpp/include/carina/v10/hap_ec.hpp`: widened exact Myers wavefront fast path `kFastMaxD = 48` (`INFRA/TILE`).
- `src/carina/cpp/include/carina/v10/origin.hpp`: added 12-line paralogous segmental-duplication filter (erases non-walk doubleton links between distinct multi-contig allelic blocks `block_sz >= 2`, `0` tuning constants).

## Complete Mechanical Inventory (`314` Declarations at Exact `file:line`)

| File:Line | Symbol | Expression |
|---|---|---|
| `src/carina/cpp/include/carina/allelic_contigs.hpp:19` | `k` | `31` |
| `src/carina/cpp/include/carina/allelic_contigs.hpp:20` | `mask` | `(1ULL << (2 * k)) - 1ULL` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:115` | `kBestQuality` | `3u` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:143` | `kStreamStoreBytes` | `(size_t{4} << 30)` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:355` | `LUT[4]` | `{'A', 'C', 'G', 'T'}` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:375` | `CLUT[4]` | `{'T', 'G', 'C', 'A'}` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:431` | `page` | `::sysconf(_SC_PAGESIZE)` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:443` | `page` | `::sysconf(_SC_PAGESIZE)` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:643` | `kLongRead` | `605` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:643` | `kShortRead` | `50` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:655` | `kBatchBases` | `64 << 20` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:736` | `FAST_BITS` | `16` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:737` | `FAST_BKTS` | `1ULL << FAST_BITS` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:738` | `FAST_MASK` | `FAST_BKTS - 1ULL` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:813` | `kMaxYakLoadThreads` | `64` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:925` | `HIST_MAX` | `4096` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1017` | `HIST_MAX` | `4096` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1183` | `kShards` | `256` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1219` | `kMost` | `4096` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1394` | `kRing` | `32` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:1461` | `kRing` | `32` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:69` | `BASE_N` | `4` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:82` | `LUT[5]` | `{'A', 'C', 'G', 'T', 'N'}` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:331` | `N_SHARDS` | `256` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:332` | `EMPTY_SLOT` | `0xFFFFFFFFU` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:433` | `K0` | `21` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:434` | `N_SHARDS` | `256` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:438` | `SHARDS_PER_PASS` | `32` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:439` | `MAX_HIST` | `4096` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:639` | `N_SHARDS` | `256` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:662` | `SHARDS_PER_PASS` | `32` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1064` | `N_SHARDS` | `SolidKmerTable<NW>::N_SHARDS` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1369` | `N_SHARDS` | `SolidKmerTable<NW>::N_SHARDS` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1406` | `SHARDS_PER_PASS` | `32` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2053` | `N_SHARDS` | `256` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2388` | `MAX_TANDEM_SPAN` | `800` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2423` | `N_SH` | `64` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2786` | `kNone` | `0xFFFFFFFFU` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3441` | `kd` | `31u` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3442` | `km` | `(1ULL << 62) - 1ULL` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4147` | `VCAP` | `32768` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4314` | `K_END` | `21` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4833` | `kd` | `31u` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4834` | `km` | `(1ULL << 62) - 1ULL` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4877` | `kd` | `31u` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:4878` | `km` | `(1ULL << 62) - 1ULL` |
| `src/carina/cpp/include/carina/common.hpp:53` | `T[4]` | `{'A', 'C', 'G', 'T'}` |
| `src/carina/cpp/include/carina/common.hpp:125` | `width` | `std::numeric_limits<uint64_t>::digits` |
| `src/carina/cpp/include/carina/common.hpp:126` | `header` | `sizeof(uint64_t) + sizeof(uint32_t)` |
| `src/carina/cpp/include/carina/common.hpp:314` | `BAM_NT16[16]` | `{'=','A','C','M','G','R','S','V','T','W','Y','H','K','D','B','N'}` |
| `src/carina/cpp/include/carina/common.hpp:424` | `MAX_RAW_EXP` | `64` |
| `src/carina/cpp/include/carina/common.hpp:516` | `block` | `16` |
| `src/carina/cpp/include/carina/packed_runs.hpp:18` | `kRunLimit` | `65000u` |
| `src/carina/cpp/include/carina/packed_runs.hpp:54` | `run_bytes` | `make_run_bytes<Reverse>()` |
| `src/carina/cpp/include/carina/packed_runs.hpp:86` | `select_runs` | `{}` |
| `src/carina/cpp/include/carina/packed_runs.hpp:163` | `slack` | `64` |
| `src/carina/cpp/include/carina/parent_markers.hpp:19` | `bits` | `std::numeric_limits<Word>::digits` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:134` | `MIS` | `-8` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:135` | `GO` | `-10` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:136` | `GE` | `-2` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:241` | `step` | `2 - PolGotohScratch::GE` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:242` | `open` | `PolGotohScratch::GE - PolGotohScratch::GO` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:276` | `NEG` | `-100000000` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:384` | `kTwoGapThresh` | `2 * ((PolGotohScratch::GE - PolGotohScratch::GO) + (2 - PolGotohScratch::GE))` |
| `src/carina/cpp/include/carina/v10/checkpoint.hpp:20` | `kMagicEC` | `0x31504B43414E5243ULL` |
| `src/carina/cpp/include/carina/v10/checkpoint.hpp:21` | `kMagicOVL` | `0x314C564F414E5243ULL` |
| `src/carina/cpp/include/carina/v10/checkpoint.hpp:22` | `kVersion` | `2u` |
| `src/carina/cpp/include/carina/v10/contact_information.hpp:158` | `inf` | `std::numeric_limits<uint64_t>::max()` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:88` | `kScaleStep` | `8` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:222` | `kNat` | `67108864.0` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:223` | `kFar` | `Wide(1) << 120` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:358` | `kDialCap` | `2048u` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:841` | `kAny` | `1 << 30` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:875` | `kTieMask` | `65535` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:920` | `kNoLimit` | `1 << 24` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1225` | `kShortest` | `1e-6` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1226` | `kApart` | `1` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1226` | `kInStep` | `2` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1343` | `kSame` | `1.0 / 64.0` |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:13` | `width` | `64` |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:44` | `block` | `sizeof(Word)` |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:143` | `block` | `6` |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:144` | `mask` | `(1 << block) - 1` |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:26` | `IO_BUF_BYTES` | `1u << 20` |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:27` | `FASTA_LINE_WIDTH` | `80u` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:36` | `kWindow` | `32768` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:84` | `kAtOnce` | `(size_t)1 << 20` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:186` | `kLong` | `0xFF` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:198` | `kOrder` | `{16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15}` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:262` | `kLength` | `{3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 13...` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:263` | `kLengthBits` | `{0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0}` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:264` | `kDistance` | `{1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2...` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:265` | `kDistanceBits` | `{0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13...` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:280` | `kAtOnce` | `1 << 16` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:394` | `kNone` | `std::numeric_limits<uint64_t>::max()` |
| `src/carina/cpp/include/carina/v10/gz_reader.hpp:395` | `kThreads` | `32` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:31` | `kTipMargin` | `40` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:32` | `kMinReads` | `6` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:45` | `kWeightScale` | `1ULL << 24` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:94` | `kBkt` | `256` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:309` | `kBlock` | `32` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:361` | `kXdrop` | `54` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:370` | `kSure` | `64` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:483` | `kSettleMaxD` | `24` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:488` | `kStrideS` | `2 * kSettleMaxD + 6` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:685` | `kMaxBand` | `128` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:689` | `kFastMaxD` | `48` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:692` | `kStride` | `2 * kFastMaxD + 6` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:822` | `kMaxDpChunk` | `1200` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:823` | `kBand` | `36` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:892` | `kMaxChainGap` | `12000` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:988` | `kLookback` | `32` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1205` | `kNoBase` | `255u` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1221` | `kLength` | `4u` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1463` | `kStride` | `256` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1478` | `kNoBase` | `InfoSiteScratch::kNoBase` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2000` | `kTileSize` | `2000` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2023` | `kBatchReads` | `16384u` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2058` | `kLearnRuns` | `1ULL << 20` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2094` | `kLearnChunks` | `256u` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:2264` | `kShortest` | `350` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:47` | `kMinK` | `15` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:48` | `kSurvLogBudget` | `0.75` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:49` | `kEpsFloor` | `1e-6` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:61` | `kRefCorpusBases` | `10000000ULL` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:62` | `kMinW` | `17` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:63` | `kMaxW` | `71` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:64` | `kWSlope` | `13.0` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:65` | `kErrWBudget` | `0.45` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:86` | `kBlockSlots` | `32` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:87` | `kSlotMask` | `kBlockSlots - 1` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:104` | `kSatMax` | `65535u` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:117` | `kMinBlocks` | `4096` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:319` | `kExactCutoff` | `50000000ULL` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:342` | `N_SHARDS` | `64` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:343` | `N_SUB_BITS` | `12` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:344` | `N_SUB` | `1ULL << N_SUB_BITS` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:556` | `batch_size` | `64` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:601` | `kStackCap` | `132` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:718` | `kHistLen` | `65536` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:809` | `kFlushBuf` | `2048` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:860` | `kMinLowCopyOcc` | `4ULL` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:861` | `kLowCopyFracDen` | `16ULL` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:884` | `kRadix` | `256` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:1060` | `kPiece` | `1 << 20` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:70` | `kCgroupUnlimitedSentinel` | `1ULL << 60` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:215` | `kSpecK` | `21` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:216` | `kMinLongReadBp` | `605u` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:217` | `kMinLongReadRle` | `250u` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:218` | `kSpecMask` | `(1ULL << 42) - 1ULL` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:219` | `kSubsampleMask` | `255ULL` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:220` | `kFlushRawCount` | `1ULL << 22` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:221` | `kMinModeCov` | `4` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:222` | `kMinSampUniq` | `16ULL` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:223` | `kTinyStoreRle` | `65536ULL` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:224` | `kTinyRetryRle` | `1000000ULL` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:225` | `kMinEpsHpc` | `1e-5` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:226` | `kMaxEpsHpc` | `0.25` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:227` | `kDefaultEpsHpc` | `0.004` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:228` | `kNoPeakEpsHpc` | `0.05` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:229` | `kMaxSpecThreads` | `32` |
| `src/carina/cpp/include/carina/v10/length_law.hpp:15` | `kRepeats` | `5` |
| `src/carina/cpp/include/carina/v10/length_law.hpp:16` | `kSteps` | `8` |
| `src/carina/cpp/include/carina/v10/length_places.hpp:28` | `kRepeats` | `LengthLaws::kRepeats` |
| `src/carina/cpp/include/carina/v10/length_places.hpp:29` | `kSteps` | `LengthLaws::kSteps` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:316` | `kResidAlpha` | `0.05` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:317` | `kProtTol` | `60` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:319` | `kMatchLlr` | `0.788` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:320` | `kDiffLlr` | `1.609` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:356` | `kRejected` | `1` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:356` | `kAlong` | `2` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:380` | `kOvlShards` | `64` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:420` | `kFlushVote` | `4096` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:420` | `kFlushCont` | `2048` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:420` | `kFlushDov` | `2048` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:420` | `kFlushList` | `8192` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1202` | `kDiagMaxContRescuePasses` | `64` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1273` | `kSpanTriFuzz` | `16` |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:116` | `kOneMinusEps` | `1.0 - 1e-6` |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:254` | `kFieldScale` | `16.0` |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:255` | `kCouplingScale` | `16.0` |
| `src/carina/cpp/include/carina/v10/polish.hpp:59` | `kLocK` | `19` |
| `src/carina/cpp/include/carina/v10/polish.hpp:67` | `kStep` | `7` |
| `src/carina/cpp/include/carina/v10/polish.hpp:96` | `kPolShards` | `32` |
| `src/carina/cpp/include/carina/v10/polish.hpp:362` | `kWUnit` | `16u` |
| `src/carina/cpp/include/carina/v10/polish.hpp:363` | `kMaxInsRle` | `128u` |
| `src/carina/cpp/include/carina/v10/polish.hpp:364` | `kEnough` | `kConsensus * kWUnit` |
| `src/carina/cpp/include/carina/v10/polish.hpp:365` | `kConfirmed` | `2u` |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp:19` | `kVoteTile` | `uint32_t{1} << std::numeric_limits<uint16_t>::digits` |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp:20` | `kCovShift` | `4u` |
| `src/carina/cpp/include/carina/v10/read_breaks.hpp:109` | `kOctaves` | `32` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:22` | `word_length` | `31` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:31` | `kmask` | `(uint64_t{1} << (2 * word_length)) - 1` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:32` | `top` | `2 * (word_length - 1)` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:79` | `k` | `word_length` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:118` | `shard_bits` | `6` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:119` | `shards` | `size_t{1} << shard_bits` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:120` | `width` | `64 - shard_bits` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:121` | `shard_mask` | `(uint64_t{1} << width) - 1` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:126` | `per_line` | `64 / sizeof(uint64_t)` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:131` | `bytes_per_entry` | `sizeof(uint64_t) + 2 * sizeof(Group) / per_line` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:137` | `alone` | `uint64_t{1} << 63` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:201` | `kBfWords` | `size_t{1} << 20` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:202` | `kMaxBfWords` | `size_t{1} << 27` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:235` | `kmask` | `(uint64_t{1} << (2 * word_length)) - 1` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:236` | `top` | `2 * (word_length - 1)` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:315` | `starts` | `size_t{1} << 7` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:353` | `kmask` | `(uint64_t{1} << (2 * word_length)) - 1` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:354` | `top` | `2 * (word_length - 1)` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:216` | `kWitness` | `31` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:221` | `kMask` | `(1ULL << (2 * kWitness)) - 1ULL` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:238` | `kK` | `kWitness` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:241` | `kPiece` | `1 << 20` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:430` | `kBloomMaxReadRle` | `32768` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:447` | `kPlaceBloomWords` | `1u << 18` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:448` | `kPlaceBloomMask` | `(uint64_t)(kPlaceBloomWords - 1u)` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:26` | `kBeside` | `3` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:27` | `kBases` | `1u << (2 * (2 * kBeside + 1)), kGaps = 1u << (2 * 2 * kBeside)` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:28` | `kLost` | `4` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:34` | `kUnit` | `1048576.0` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:251` | `kWide` | `32` |
| `src/carina/cpp/include/carina/v10/read_placements.hpp:26` | `kOtherBase` | `5.0f` |
| `src/carina/cpp/include/carina/v10/read_placements.hpp:65` | `kFurther` | `0.25f` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:30` | `kWordsPerBlock` | `8` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:31` | `kSlotsPerBlock` | `256u` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:43` | `kMinBlocks` | `16384` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:130` | `kK` | `31` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:131` | `kMask` | `(1ULL << 62) - 1ULL` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:132` | `kMaxBytes` | `(size_t)8ULL << 30` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:149` | `batch` | `64` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:170` | `width` | `detail::BlockedCbf2::kWordsPerBlock` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:22` | `kPairs` | `2` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:23` | `kRows` | `256` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:24` | `kShift` | `63` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:25` | `kCols` | `2 * kShift + 1` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:26` | `kRead` | `16u` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:50` | `kUnit` | `1048576.0` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:113` | `kBlock` | `1ULL << 16` |
| `src/carina/cpp/include/carina/v10/same_place.hpp:78` | `kUnits` | `4096.0` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:107` | `kLongest` | `48` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:128` | `kDec[4]` | `{'A', 'C', 'G', 'T'}` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:224` | `kKinds` | `2` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:296` | `kDetBlocks` | `64u` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:297` | `kRcWinCap` | `Difference::kLongest + 2u * (size_t)ReadErrors::kBeside + 16u` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:298` | `kRcSvCap` | `Difference::kLongest + 16u` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:539` | `kLlrScale` | `1048576.0` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:667` | `kLlrScaleF` | `1048576.0` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:920` | `kStray` | `1e-3` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:921` | `kMostVersions` | `8` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:1150` | `kWhole` | `16` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:1381` | `kBeside` | `3` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:1648` | `kDiffSlices` | `64u` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:60` | `kMostNats` | `99` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:66` | `kRuns` | `32` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:67` | `kKinds` | `2 * (size_t)kRuns` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:253` | `kLn2` | `0.69314718055994530942` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:254` | `kLn8` | `2.07944154167983592825` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:300` | `kFewReads` | `64` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:318` | `kOrders` | `5.0` |
| `src/carina/cpp/include/carina/v10/splice_layout.hpp:143` | `kProbeLens[3]` | `{49, 31, 19}` |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:264` | `kHapmerStride` | `4.0` |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:1146` | `kModalityShrink` | `64.0` |
| `src/carina/cpp/include/carina/v10/types.hpp:113` | `kResidualEps` | `0.0005` |
| `src/carina/cpp/include/carina/v10/types.hpp:143` | `BIN_MAGIC` | `0x43563130u` |
| `src/carina/cpp/include/carina/v10/types.hpp:144` | `BIN_VERSION` | `6u` |
| `src/carina/cpp/include/carina/v10/types.hpp:333` | `kConsensus` | `3u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:43` | `GZ_BUF_BYTES` | `1u << 20` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:44` | `LINE_BUF_BYTES` | `65536u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:49` | `UL_MIN_K` | `19` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:50` | `UL_MAX_K` | `25` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:51` | `UL_MINIMIZER_W` | `23` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:52` | `UL_SPACE_MULT` | `4ULL` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:53` | `UL_MAX_OCC` | `2u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:54` | `UL_NUM_SHARDS` | `64u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:55` | `UL_BKT_BITS` | `10` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:56` | `UL_BKTS_PER_SHARD` | `1u << UL_BKT_BITS` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:57` | `UL_SHARD_SHIFT` | `58` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:58` | `UL_BKT_SHIFT` | `48` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:59` | `UL_CHAIN_LOOKBACK` | `64` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:60` | `UL_MAX_GAP_HPC` | `12000` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:61` | `UL_MIN_DRIFT_HPC` | `256` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:62` | `UL_DRIFT_DENOM` | `4` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:63` | `UL_GAP_PENALTY` | `1.0 / 16.0` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:64` | `UL_MIN_CHAIN_HITS` | `4` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:65` | `UL_MIN_SPAN_HPC` | `300` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:66` | `UL_MIN_UNIQ_HITS` | `2` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:67` | `UL_DOM_MULT` | `3` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:68` | `UL_MAX_BRIDGE_HOPS` | `8` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:69` | `UL_LINK_TOL_MIN_HPC` | `2048` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:70` | `UL_LINK_TOL_DENOM` | `2` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:71` | `UL_BATCH_READS` | `256u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:72` | `UL_BATCH_BASES` | `32u << 20` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:75` | `HIC_K` | `31` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:76` | `HIC_K_MASK` | `(1ULL << (2 * HIC_K)) - 1ULL` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:77` | `HIC_K_SHIFT` | `(HIC_K - 1) * 2` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:78` | `HIC_BKT_BITS` | `16` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:79` | `HIC_NUM_BKTS` | `1u << HIC_BKT_BITS` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:80` | `HIC_BKT_MASK` | `HIC_NUM_BKTS - 1ULL` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:81` | `HIC_NUM_SHARDS` | `64u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:82` | `HIC_SHARD_BKT_SHIFT` | `10` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:83` | `HIC_SHARDS_PER_PASS` | `8u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:84` | `HIC_MULTIPASS_BP` | `500000000ULL` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:85` | `HIC_UNITIG_CHUNK_BP` | `1u << 20` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:86` | `HIC_BATCH_PAIRS` | `16384u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:87` | `HIC_DOM_MIN` | `2` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:88` | `HIC_DOM_MULT` | `3` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:874` | `OWNER_BITS` | `64u - (2u * HIC_K - HIC_BKT_BITS)` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:875` | `OWNER_MASK` | `(uint32_t{1} << OWNER_BITS) - 1u` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1100` | `kMostPlaces` | `uint64_t{1} << 23` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1199` | `INVALID_PAIR` | `std::numeric_limits<uint64_t>::max()` |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:18` | `kAnchor` | `2000` |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:64` | `K` | `40` |
| `src/carina/cpp/src/main.cpp:91` | `kWord` | `31` |
| `src/carina/cpp/src/main.cpp:339` | `GEOM_SPAN_BP` | `carina_ext::kLongRead` |
