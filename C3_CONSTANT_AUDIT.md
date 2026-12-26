# CARINA Numeric Constant Inventory (`C3_CONSTANT_AUDIT.md`)

CARINA exposes **zero user-facing algorithmic tuning knobs** in its Python API, CLI, and native binary (only input and output paths, optional parental k-mer, FASTQ, ultra-long and Hi-C files, thread count, and temporary directory). Tables 2 and 3 record sweeps measured on earlier versions; tables 4 to 6 and all line numbers are verified directly against the current source tree.

> **How to read the classes.** `DERIVED`: follows from the likelihood or a definition. `INFRA`: memory, buffers, sentinels, fixed-point resolution. `FLAT`: halved and doubled without effect on N50 (5 %), wrong joins or coverage. *Sensitive*: a derived or defined value whose doubling or halving does matter. **OPEN**: no derivation, and it matters; it stays on the open list until a derived rule replaces it. `HEURISTIC (unswept)`: neither derived nor measured.

## 1. Short-Read Multi-k Gap Closer (`carina_short_multik.hpp`, Operational Envelopes)

| File:Line | Symbol / Expression | Value(s) | Class | Rationale |
|---|---|---|---|---|
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3062` | `max_bridge_gap` (`std::clamp(ins.ins_hi, 200.0, 4096.0)`) | `200.0`, `4096.0` | `INFRA` / `DERIVED` | Upper gap bound comes from empirical paired-end insert-size upper quantile `ins.ins_hi`; `[200, 4096]` bp is an operational safety envelope preventing runaway local BFS. |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3063` | `max_bridge_gap` (`std::clamp(max_read_len, 200.0, 4096.0)`) | `200.0`, `4096.0` | `INFRA` / `DERIVED` | Fallback when paired-end insert statistics are absent: bounded to `max_read_len` inside the same `[200, 4096]` bp operational BFS envelope. |

## 2. Measured Sweep of the Graph and Consensus Stages (0.5x and 2x)

Each constant was changed in the source, compiled, and run from the same corrected reads and overlaps. Constants that are new or whose code changed were measured on pre-release v1.0 engine sweeps (e.g., chr20 primary N50 34.01 Mb baseline vs 38.54 Mb at v1.0.0), on thirteen open data sets: human chr20 and chr1 (35x and 30x HiFi, with and without parental k-mers), the MHC region of a second person, fly (F1 hybrid), worm, cress, two triploid yeasts, fission yeast at 20x and 93x, and *P. aeruginosa*. (The rules for contradicting reads, for the choice of the scale and for the weight of a differing site were measured on the final code; the others of table 2.1 one step before that choice changed, which leaves 9 of the 13 sets as they were and the others within 5 % of their N50.) The constants of the other tables were measured on the version before, on eleven of these sets, and their code is unchanged. "Wrong steps" are neighbouring reads of a contig that do not lie next to each other on either true haplotype (human sets). "Identical" means the same contigs base by base.

| Set | Contigs | N50 (Mb) | Primary contigs | Primary N50 (Mb) | Wrong steps | Primary: wrong on both haplotypes | Primary coverage (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| chr20 | 41 | 25.84 | 19 | 34.01 | 12 | 0 | - |
| chr20 with parents | 42 | 24.06 | 13 | 33.99 | 13 | 0 | - |
| chr1 | 64 | 70.42 | 27 | 131.08 | 2 | 0 | - |
| chr1 with parents | 55 | 66.60 | 30 | 131.09 | 2 | 0 | - |
| MHC | 2 | 4.96 | 1 | 4.96 | - | - | - |
| fly | 1405 | 10.96 | 696 | 23.18 | - | - | 93.19 |
| worm | 54 | 6.22 | 40 | 6.17 | - | - | 97.38 |
| cress | 240 | 18.62 | 143 | 23.19 | - | - | 99.74 |
| triploid yeast A | 93 | 0.79 | 45 | 0.81 | - | - | 96.82 |
| triploid yeast B | 117 | 0.80 | 50 | 0.91 | - | - | 97.07 |
| fission yeast 20x | 33 | 3.28 | 14 | 4.78 | - | - | 99.25 |
| fission yeast 93x | 31 | 4.73 | 8 | 4.73 | - | - | 99.26 |
| P. aeruginosa | 13 | 6.71 | 13 | 6.71 | - | - | 94.47 |

### 2.1 Constants that are new or whose code changed (this version, thirteen sets)

| Where | Value | What it decides | At the lower value | At the higher value | Class |
|---|---|---|---|---|---|
| `string_graph.hpp:1774` | -ln(rate of walk ends) | evidence that makes a join as reliable as an ordinary overlap | 0.5x: 2 of 13 identical; chr20 contigs 41 -> 36, wrong steps 12 -> 16; chr1 primary steps wrong on both haplotypes 0 -> 2; chr1 with parents contigs 55 -> 33; cress N50 18.62 -> 23.19 Mb; triploid yeast B N50 0.80 -> 0.92 Mb, contigs 116 -> 102 | 2x: 1 of 13 identical; chr20 contigs 41 -> 46; chr20 with parents contigs 42 -> 47; chr1 contigs 64 -> 88, primary 258.5 -> 251.3 Mb, primary steps wrong on both haplotypes 0 -> 11; chr1 with parents contigs 55 -> 81; fly N50 10.96 -> 7.89 Mb, primary N50 23.18 -> 21.54 Mb; worm N50 6.22 -> 5.01 Mb, primary N50 6.22 -> 5.06 Mb; triploid yeast B contigs 116 -> 136; fission yeast 93x N50 4.73 -> 3.29 Mb | DERIVED, **sensitive both ways** |
| `string_graph.hpp:1847` | 1 | one locus against one more copy (Poisson) | 0.5x: 9 of 13 identical; chr1 contigs 64 -> 96; triploid yeast A N50 0.79 -> 0.71 Mb, contigs 93 -> 168, primary N50 0.81 -> 0.74 Mb, primary 12.4 -> 12.8 Mb; triploid yeast B N50 0.80 -> 0.66 Mb, contigs 116 -> 244, primary N50 0.91 -> 0.79 Mb, primary 12.4 -> 12.9 Mb | 2x: 7 of 13 identical; chr20 contigs 41 -> 24, wrong steps 12 -> 22, primary steps wrong on both haplotypes 0 -> 2; chr20 with parents contigs 42 -> 28, wrong steps 13 -> 23, primary steps wrong on both haplotypes 0 -> 1; triploid yeast B N50 0.80 -> 0.92 Mb, contigs 116 -> 76 | DERIVED, **sensitive both ways** |
| `string_graph.hpp:1879` | 1/2 | two ways are two versions of one place if most reads of the shorter contradict the other | 0.5x: 10 of 13 identical; elsewhere the same N50 (within 5 %) and wrong steps | 1.5x: 11 of 13 identical; fly primary N50 23.18 -> 21.55 Mb | majority, mildly sensitive above |
| `string_graph.hpp:1854` | 1 join; 2 joins + 1 coverage gap | evidence against walking a contig of one parent twice | 0.5x: 12 of 13 identical; chr1 with parents contigs 55 -> 61, primary N50 131.09 -> 70.53 Mb | 2x: identical (13 of 13 sets) | DERIVED, sensitive below on chr1 with parents |
| `copy_flow.hpp:827` | 1 | an artefact is contradicted by fewer reads than show it | 0.5x: 9 of 13 identical; elsewhere the same N50 (within 5 %) and wrong steps | 2x: 10 of 13 identical; elsewhere the same N50 (within 5 %) and wrong steps | FLAT |
| `copy_flow.hpp:551` | -ln(rate of walk ends) | a scale at which the whole genome is there more often is taken if it is as certain as an ordinary join | 0.5x: identical (13 of 13 sets) | 2x: identical (13 of 13 sets) | FLAT |
| `copy_flow.hpp:991` | 1 | reads that differ from the others at m places repeat an error m times (when scales are compared) | 0.5x: identical (13 of 13 sets) | 2x: identical (13 of 13 sets) | FLAT |
| `types.hpp:115` | 0.0005 | errors per base that correction leaves and the estimated rate does not show: weight of one differing site | 0.5x: identical (13 of 13 sets) | 2x: identical (13 of 13 sets) | FLAT |
| `string_graph.hpp:1976` | 1/2 | how often similar sequence that a junction shares lies at another locus, beforehand | 0.5x: 12 of 13 identical; elsewhere the same N50 (within 5 %) and wrong steps | 1.5x: 11 of 13 identical; elsewhere the same N50 (within 5 %) and wrong steps | convention (equal odds), FLAT |
| `string_graph.hpp:1894` | 1/2 | how often a stretch is a circle of its own where no circle is found: half of one stretch assumed | 0.5x: identical (13 of 13 sets) | 2x: 12 of 13 identical; fission yeast 93x N50 4.73 -> 3.29 Mb | convention, sensitive above on one set |
| `string_graph.hpp:2280` | ln 2 | primary assembly: a repeat is passed once more if that is likelier than not | 0.5x: identical (13 of 13 sets) | 2x: identical (13 of 13 sets) | DERIVED, FLAT |
| `string_graph.hpp:2716` | -ln(rate of walk ends) | primary assembly: evidence that two contigs lie at one locus | 0.5x: 2 of 13 identical; elsewhere the same N50 (within 5 %) and wrong steps | 2x: 4 of 13 identical; fly primary N50 23.18 -> 21.55 Mb | DERIVED, mildly sensitive above on fly |
| `primary_walks.hpp:154` | 1 | primary assembly: two contigs share more than each has alone | 0.5x: 8 of 13 identical; chr1 primary steps wrong on both haplotypes 0 -> 4 | 2x: 8 of 13 identical; fly primary N50 23.18 -> 21.55 Mb | majority, **sensitive below** (chr1: 0 -> 4 wrong steps) |
| `primary_walks.hpp:482` | 1/2 | primary assembly: a stretch between two shared ones is held if the other is at least half as long | 0.5x: 9 of 13 identical; elsewhere the same N50 (within 5 %) and wrong steps | 2x: 8 of 13 identical; elsewhere the same N50 (within 5 %) and wrong steps | FLAT |

### 2.2 Copy-number flow and junctions (version before, eleven sets)

| Where | Value | What it decides | At the lower value | At the higher value | Class |
|---|---|---|---|---|---|
| `copy_flow.hpp:117` | 2^26 per nat | fixed-point resolution of costs | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | INFRA |
| `copy_flow.hpp:424` | 65,535 (below 0.001 nat) | breaks exact ties by a strand-symmetric hash | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | INFRA |
| `copy_flow.hpp:433` | two walk ends + 1.0 | costs are cut off where a traversal is certain or excluded; the margin only keeps the inequality strict | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | DERIVED |
| `copy_flow.hpp:78` | 8 | step of cost scaling, runtime only | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | INFRA |
| `copy_flow.hpp:351` | 0.5, 0.5 | artefact rates before the first round | 0.5x: 7 of 11 identical; chr1 wrong steps 2 -> 4 | 1.8x: 10 of 11 identical; elsewhere the same N50 (within 5 %) and wrong steps | start value, sensitive below on chr1 |
| `copy_flow.hpp:353` | 0.5 | share of places with reduced coverage before the first round | 0.5x: 10 of 11 identical; elsewhere the same N50 (within 5 %) and wrong steps | 1.8x: identical (11 of 11 sets) | FLAT |
| `copy_flow.hpp:879` | 1 / (2 n + 2) | rate of walk ends before the first round | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | FLAT |
| `copy_flow.hpp:922` | 1 | one pseudo-event per learned rate | 0.5x: 9 of 11 identical; chr1 with parents wrong steps 2 -> 4 | 2x: identical (11 of 11 sets) | convention (add one), sensitive below on chr1 |
| `copy_flow.hpp:546` | typical read density | depth at which the search for the scale starts (then a half, a third ... of it) | 0.5x: 10 of 11 identical; elsewhere the same N50 (within 5 %) and wrong steps | 2x: 9 of 11 identical; yeast N50 0.42 -> 0.36 Mb | start value, sensitive above on one yeast |
| `copy_flow.hpp:558` | 1 read start per read length | thinnest scale looked at: below it nothing is contiguous | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | FLAT |
| `copy_flow.hpp:558` | cost of the best solution | a scale is looked at as long as stating its copy numbers alone costs less than the best solution leaves unexplained | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | DERIVED |
| `copy_flow.hpp:1002` | ln x per unitig | price of stating that a unitig is walked x times, when scales are compared | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | DERIVED |
| `copy_flow.hpp:946` | 1/2 | an artefact is the version that fewer reads show | 0.5x: 5 of 11 identical; fly N50 11.6 -> 9.7 Mb, contigs 929 -> 1026 | 1.8x: 8 of 11 identical; cress N50 18.6 -> 22.1 Mb; yeast N50 0.42 -> 0.36 Mb | DERIVED, **sensitive both ways** |
| `string_graph.hpp:1402` | 1.5 | a contig of one read that no other read touches is no contig | 1.0x: 8 of 11 identical; cress contigs 208 -> 261 | 2x: 8 of 11 identical; yeast N50 0.42 -> 0.36 Mb | **OPEN**, mildly sensitive both ways |
| `string_graph.hpp:2820` | 2 | a contig needs a second read | - | 2x: 1 of 11 identical; cress contigs 208 -> 127; fly contigs 929 -> 734, coverage 93.8 -> 93.7 %; fission yeast 20x contigs 28 -> 24; P. aeruginosa contigs 11 -> 3 | definition |
| `string_graph.hpp:2820` | 250 bp | shortest contig written | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | FLAT |
| `string_graph.hpp:800` | 1/2 | an overlap less than half as long as the best ones at both of its ends is left out before the flow | 0.5x: 2 of 11 identical; chr1 with parents N50 66.6 -> 70.4 Mb, wrong steps 2 -> 6; chr1 wrong steps 2 -> 4, contigs 92 -> 112; MHC N50 5.0 -> 3.5 Mb; cress N50 18.6 -> 22.1 Mb; fly N50 11.6 -> 9.7 Mb, coverage 93.8 -> 93.7 %; yeast N50 0.42 -> 0.33 Mb | 1.5x: 1 of 11 identical; chr20 with parents N50 24.1 -> 21.0 Mb; chr1 with parents N50 66.6 -> 59.3 Mb, wrong steps 2 -> 5, contigs 55 -> 61; chr20 N50 25.8 -> 23.3 Mb; chr1 N50 70.3 -> 61.6 Mb, wrong steps 2 -> 4; MHC N50 5.0 -> 3.4 Mb; worm N50 6.2 -> 5.1 Mb; cress N50 18.6 -> 22.1 Mb; fly N50 11.6 -> 13.5 Mb; fission yeast 20x contigs 28 -> 25 | **OPEN CLIFF** (inherited) |

### 2.3 Before the flow: transitive reduction and the parental overlap filter (version before)

| Where | Value | What it decides | At the lower value | At the higher value | Class |
|---|---|---|---|---|---|
| `string_graph.hpp:3179` | 0.25 x 4 ln 2 | parental evidence at which overlaps between contigs of different parents are removed before the flow | 0.5x: 9 of 11 identical; chr1 with parents N50 66.6 -> 38.1 Mb, wrong steps 2 -> 3 | 2x: 9 of 11 identical; elsewhere the same N50 (within 5 %) and wrong steps | **OPEN CLIFF** below (inherited) |
| `string_graph.hpp:3128` | 2 x 4 ln 2 | gain needed to split a contig that changes parent | 0.5x: identical (11 of 11 sets) | 2x: identical (11 of 11 sets) | FLAT |
| `phase_solver.hpp:49` | 4 ln 2 | clear parental evidence (4 : 0) | 0.5x: 9 of 11 identical; chr1 with parents N50 66.6 -> 38.1 Mb, wrong steps 2 -> 3 | 2x: 9 of 11 identical; elsewhere the same N50 (within 5 %) and wrong steps | **OPEN CLIFF** below (through the filter above) |
| `string_graph.hpp:698` | 128, 1/8 | tolerance of the transitive reduction | 0.5x: identical (11 of 11 sets) | 2x: 10 of 11 identical; elsewhere the same N50 (within 5 %) and wrong steps | FLAT |

Without the parental filter: 9 of 11 sets identical, chr1 with parents unchanged (55 contigs, NGA50 66.6 / 70.4 Mb), chr20 with parents 41 -> 44 contigs and 24.1 -> 23.2 Mb for haplotype 1.

### 2.4 Labels: which haplotype a contig belongs to (version before)

These constants never change a contig, only the file it is written to. Measured on the seven diploid sets (a haploid genome is complete in every file). "Primary a -> b % at c -> d x": reference covered and mean number of times it is covered; "both alleles in one file": sequence whose two alleles landed in the same haplotype file.

| Where | Value | What it decides | At the lower value | At the higher value | Class |
|---|---|---|---|---|---|
| `phase_solver.hpp:81` | sqrt(3) | seed count above which a contig takes no part in pairing alleles | 0.5x: 0 of 7 identical; chr20 both alleles in one file 0.2 -> 55.3 Mb; chr1 primary 265 -> 248 Mb, both alleles in one file 1.8 -> 2.5 Mb; fly primary 92.5 -> 70.3 % at 1.11 -> 1.43x; yeast primary 96.0 -> 89.8 % at 1.12 -> 1.58x | 2x: 1 of 7 identical; chr20 both alleles in one file 0.2 -> 3.0 Mb; chr1 both alleles in one file 1.8 -> 2.8 Mb; fly primary 92.5 -> 93.2 % at 1.11 -> 1.10x; yeast primary 96.0 -> 95.5 % at 1.12 -> 1.10x | **OPEN CLIFF** (inherited) |
| `phase_solver.hpp:254` | 16 | saturation of parental evidence in belief propagation | 0.5x: 6 of 7 identical; yeast primary 96.0 -> 95.5 % at 1.12 -> 1.08x | 2x: 5 of 7 identical; yeast primary 96.0 -> 95.5 % at 1.12 -> 1.08x | FLAT |
| `phase_solver.hpp:255` | 16 | saturation of couplings | 0.5x: 5 of 7 identical; chr1 both alleles in one file 1.8 -> 1.3 Mb; yeast primary 96.0 -> 96.1 % at 1.12 -> 1.16x | 2x: 6 of 7 identical; yeast primary 96.0 -> 95.6 % at 1.12 -> 1.10x | FLAT |
| `string_graph.hpp:1192` | 64 | normalisation of couplings per kind of data | 0.5x: 3 of 7 identical; yeast primary 96.0 -> 96.1 % at 1.12 -> 1.16x | 2x: 3 of 7 identical; chr1 both alleles in one file 1.8 -> 1.3 Mb; yeast primary 96.0 -> 96.1 % at 1.12 -> 1.16x | FLAT |
| `phase_solver.hpp:268` | 1/4 | slope of couplings | 0.5x: 3 of 7 identical; fly primary 92.5 -> 92.9 % at 1.11 -> 1.11x; yeast primary 96.0 -> 96.1 % at 1.12 -> 1.16x | 2x: 3 of 7 identical; chr1 both alleles in one file 1.8 -> 1.3 Mb; yeast primary 96.0 -> 96.1 % at 1.12 -> 1.16x | FLAT |
| `phase_solver.hpp:250` | 512 | most rounds of belief propagation | 0.5x: identical (7 of 7 sets) | 2x: identical (7 of 7 sets) | FLAT |
| `string_graph.hpp:2965` | 1/4 | share of phased reads above which a two-copy contig is no shared one | 0.5x: 5 of 7 identical; elsewhere primary coverage within 0.3 points | 2x: 6 of 7 identical; elsewhere primary coverage within 0.3 points | FLAT |
| `string_graph.hpp:2971` | 16 | cap on parental evidence for the owner | 0.5x: identical (7 of 7 sets) | 2x: identical (7 of 7 sets) | FLAT |
| `string_graph.hpp:2978` | 6 | cap on the belief for the owner | 0.5x: 5 of 7 identical; elsewhere primary coverage within 0.3 points | 2x: 5 of 7 identical; elsewhere primary coverage within 0.3 points | FLAT |
| `string_graph.hpp:2990` | 8 | cap on evidence from alleles for the owner | 0.5x: 3 of 7 identical; fly primary 92.5 -> 89.7 % at 1.11 -> 1.08x; yeast primary 96.0 -> 96.0 % at 1.12 -> 1.16x | 2x: identical (7 of 7 sets) | sensitive below |
| `string_graph.hpp:2899` | 8 | cap on contradicting reads as evidence for alleles | 0.5x: 3 of 7 identical; yeast primary 96.0 -> 95.8 % at 1.12 -> 1.10x | 2x: 4 of 7 identical; chr1 primary 265 -> 253 Mb, both alleles in one file 1.8 -> 14.0 Mb; fly primary 92.5 -> 90.4 % at 1.11 -> 1.09x; yeast primary 96.0 -> 96.1 % at 1.12 -> 1.16x | **OPEN**, sensitive above |
| `string_graph.hpp:2883` | 1/4 | share of minimizers that makes two contigs alleles | 0.5x: 6 of 7 identical; elsewhere primary coverage within 0.3 points | 2x: 2 of 7 identical; elsewhere primary coverage within 0.3 points | FLAT |
| `string_graph.hpp:2883` | 4 | fewest shared minimizers of alleles | 0.5x: identical (7 of 7 sets) | 2x: identical (7 of 7 sets) | FLAT |
| `string_graph.hpp:2867` | 4 | contigs a minimizer may occur in | 0.5x: 1 of 7 identical; elsewhere primary coverage within 0.3 points | 2x: 3 of 7 identical; elsewhere primary coverage within 0.3 points | FLAT |
| `string_graph.hpp:2848` | 23, 81 | minimizer length and window for alleles | 0.5x: 2 of 7 identical; chr1 both alleles in one file 1.8 -> 3.5 Mb | 2x: 4 of 7 identical; elsewhere primary coverage within 0.3 points | mildly sensitive below |

### 2.5 Consensus from the likeliest reads (`read_consensus.hpp`, `read_support.hpp`, `run_length.hpp`; version before)

31-mers of the assembly that the true genome does not have, chr20 with parents (11,995 with the values shipped; measured before the present run length of a contig got error rates of its own, which leaves 12,020 on the current overlaps).

| Where | Value | What it decides | At the lower value | At the higher value | Class |
|---|---|---|---|---|---|
| `read_consensus.hpp:148` | 2 windows + seed | distance at which unconfirmed places are handled together | 0.5x: 12,442 (+3.7 %) | 2x: 14,274 (+19.0 %) | **OPEN**, sensitive both ways |
| `read_consensus.hpp:350` | 30 nats | a read counts here unless another place is that much likelier | 0.5x: 12,091 (+0.8 %) | 2x: 11,891 (-0.9 %) | FLAT |
| `read_consensus.hpp:331` | 5 | cost of a base difference when a read is placed | 0.5x: 11,936 (-0.5 %) | 2x: 11,893 (-0.9 %) | FLAT |
| `read_consensus.hpp:335` | 5.5 + 0.25 per base | cost of a gap when a read is placed | 0.5x: 12,079 (+0.7 %) | 2x: 11,991 (-0.0 %) | FLAT |
| `read_consensus.hpp:332` | 1 | cost of a run that differs by two or more | 0.5x: 12,128 (+1.1 %) | 2x: 12,142 (+1.2 %) | FLAT |
| `read_consensus.hpp:340` | 0.02 | gain per matching base | 0.5x: 11,926 (-0.6 %) | 2x: 12,240 (+2.0 %) | FLAT |
| `read_consensus.hpp:323` | 50 bases | differences closer than this are one event | 0.5x: 11,991 (-0.0 %) | 2x: 11,988 (-0.1 %) | FLAT |
| `read_consensus.hpp:342` | 8 | weight of the parental label of a read | 0.5x: 11,999 (+0.0 %) | 2x: 12,011 (+0.1 %) | FLAT |
| `read_consensus.hpp:287` | 4 x error + 0.025 | widest divergence of an alignment | 0.5x: 11,958 (-0.3 %) | 2x: 11,943 (-0.4 %) | FLAT |
| `read_consensus.hpp:207` | 128 to 1,000 | diagonal distance within a chain | 0.5x: 11,995 (+0.0 %) | 2x: 11,995 (+0.0 %) | FLAT |
| `read_consensus.hpp:211` | 3 | fewest seeds of a placement | 0.5x: 11,995 (+0.0 %) | 2x: 11,995 (+0.0 %) | FLAT |
| `read_consensus.hpp:242` | 8 | placements looked at per read | 0.5x: 11,995 (+0.0 %) | 2x: 11,995 (+0.0 %) | FLAT |
| `read_support.hpp:138` | 1/16 | prior odds that a 31-mer seen once is an error | 0.5x: 11,995 (+0.0 %) | 2x: 11,995 (+0.0 %) | FLAT |
| `run_length.hpp:54` | 2^-d | length differences never seen: half as likely per base | 0.5x: 11,985 (-0.1 %) | 2x: 11,965 (-0.3 %) | FLAT |
| `run_length.hpp:66` | 1 | weight of that prior: one read | 0.5x: 11,995 (+0.0 %) | 2x: 11,995 (+0.0 %) | FLAT |
| `run_length.hpp:43` | 2 | step of the search for the smoothing strength | 0.75x: 11,995 (+0.0 %) | 2x: 11,995 (+0.0 %) | FLAT |
| `run_length.hpp:22` | 256 | run lengths with frequencies of their own | 0.5x: 11,995 (+0.0 %) | - | INFRA |
| `run_length.hpp:23` | 63 | largest length difference told apart | 0.5x: 11,995 (+0.0 %) | - | INFRA |

### 2.6 Open list

1. **Dominated overlaps left out before the flow** (`string_graph.hpp`, factor 1/2, inherited): a cliff at 1.5x. Leaving the rule out costs little on average but is not better everywhere.
2. **Parental overlap filter in front of the flow** (0.25 x 4 ln 2, inherited): a cliff at half its value. The flow prices parental conflicts itself; the filter can go once walks that end next to each other are joined after the flow.
3. **Seed count above which a contig takes no part in pairing alleles** (sqrt 3, inherited): a cliff at half its value, labels only.
4. **Search for the depth of one copy**: the start is no longer a cliff (0.5x: one contig more on fly, nothing else; 2x: one yeast set loses 13 % of its N50), because a half, a third and so on of it are tried as well. What stays open is that in arrays of a hundred and more copies (centromeres, ribosomal genes) every search ends in one of several local optima; on cress they differed by up to 1,000 of 55,000 nats.
5. **Cap on contradicting reads as evidence for alleles** (8): twice its value puts 14 instead of 1.8 Mb of chr1 without parents into the same file twice.
6. **Distance at which unconfirmed places are handled together** (two seed windows): 4 % more absent 31-mers at half, 19 % more at twice its value.
7. **A contig of one read that no other read touches is no contig** (1.5 reads, inherited): cress 208 -> 261 contigs at 1.0, one yeast set -13 % N50 at 3.0.
8. **Scores of the alignments between reads and contigs** (-8, -10, -2 and the limits of the band; `carina_ext_graph.hpp`, inherited): not swept.
9. **Derived but sensitive**: the bar for joins, the Poisson test for one more copy, the share of reads that makes an artefact, and the rule that two contigs of the primary assembly share more than each has alone. Their values follow from the model; the table shows what an error in the model would cost. Two starting values (artefact rates, one pseudo-event) change two read steps on chr1 when halved.

## 3. Earlier Sweeps of Stages That Did Not Change

| File:Line | Symbol | Values Probed | Measured Effect | Class |
|---|---|---|---|---|
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:757` | `soft_keep` | `clamp(2*med,64,256)` vs `clamp(6*med,128,512)` | Diploid 66.5 Mb Trio: `64` gives `n=70/30`, exact-ref CT0 `18,961/11,388`, `180.6s` (vs `186`: `n=87/34`, CT0 `16,285` on h2, `187.6s`), and 248 Mb chr1 retains 99.7% overlap continuity (`2/614` dead ends >= 500 kb). | `SENSITIVE (measured)` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:414,418` | dovetail overflow (`cap_b/2`, `1/4`) | `1/4` vs `1/2` | flat on chr20 without parents; fly N50 3.57 -> 2.69 Mb, primary NGA50 1.67 -> 2.21 Mb | `SENSITIVE (measured)` |

## 4. All `constexpr` / `static const` Named Numeric Constants (Incl. Fixed Arrays)

| File:Line | Symbol | Expression | Class | Inline Note |
|---|---|---|---|---|
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:78` | `kScaleStep` | `8` | `INFRA (swept)` | runtime only: epsilon divisor per phase |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:117` | `kNat` | `67108864.0` | `INFRA (swept)` | fixed-point resolution of one nat (2^26) |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:186` | `kFar` | `(Wide(1) << 120)` | `INFRA` | 128-bit shortest-path unreachable sentinel |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:215` | `kFar` | `(Wide(1) << 120)` | `INFRA` | 128-bit shortest-path unreachable sentinel |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:424` | `kTieMask` | `65535` | `INFRA (swept)` | ties are broken below 0.001 nat |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:440` | `kNoLimit` | `1 << 24` | `INFRA` | more than any genome repeats a sequence; keeps sums in range |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:687` | `kShortest` | `1e-6` | `INFRA` | a unitig is longer than its overlaps; guards the logarithm only |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:688` | `kApart` | `1, kInStep = 2` | `INFRA` | chimeras: do the two unitigs they connect share sequence at that place? |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:13` | `width` | `64` | `INFRA` | 64-bit word width for bit-parallel banded edit-distance DP |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:143` | `block` | `6` | `INFRA` | 6-step lookup-table block width for exact X-drop peak scanning (12 KiB table) |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:144` | `mask` | `(1 << block) - 1` | `INFRA` | 6-bit mask indexing the X-drop walk lookup table |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:25` | `IO_BUF_BYTES` | `1u << 20` | `INFRA` | 1 MiB stdio buffer for streaming I/O |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:26` | `FASTA_LINE_WIDTH` | `80u` | `INFRA` | Standard 80-column FASTA wrap width |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:36` | `kWeightScale` | `1ULL << 24` | `INFRA` | fixed-point 1/occ scale |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:79` | `kBkt` | `256` | `INFRA` | radix partition buckets (fits in L1) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:290` | `kMaxDpSpan` | `2000` | `HEURISTIC (unswept)` | max trimmed unanchored DP gap length (du==dv exits via memcmp above) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:291` | `kMaxBand` | `128` | `HEURISTIC (unswept)` | max DP half-band width (matches caller cap) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:347` | `kMaxDpChunk` | `1200` | `INFRA` | per-step banded X-drop extension window |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:348` | `kBand` | `36` | `HEURISTIC (unswept)` | X-drop half-band width |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:349` | `kXdrop` | `54` | `HEURISTIC (unswept)` | X-drop termination threshold |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:350` | `kMaxTotalDp` | `4800` | `HEURISTIC (unswept)` | cumulative DP budget to cap divergent tails |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:492` | `kLookback` | `32` | `HEURISTIC (unswept)` | anchor chaining DP lookback window |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:493` | `kMaxChainGap` | `12000` | `HEURISTIC (unswept)` | max span between consecutive PSV anchors |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:609` | `kTipMargin` | `40` | `HEURISTIC (unswept)` | excluded alignment terminal RLE tokens (matches X-drop margin) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:679` | `kEpsFloor` | `1e-6` | `INFRA` | numerical probability guard floor |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:680` | `kOneMinusEps` | `1.0 - 1e-9` | `HEURISTIC (unswept)` | numerical probability ceiling below 1 |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:807` | `kTipMargin` | `40` | `HEURISTIC (unswept)` | excluded alignment terminal RLE tokens (matches X-drop margin) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:906` | `kMinAltFrac` | `0.05` | `HARMLESS_FLAT (<=60x identical; >=100x suppresses 2-4% coincident errors)` | 1/20 copy-fraction floor (preserves 15-copy segdup PSVs at 6.7%, suppresses 2-4% coincident errors at >=100x) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1135` | `kPhiBaseDisp` | `0.002` | `HEURISTIC (unswept)` | baseline Beta-Binomial overdispersion for motif noise |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1136` | `kPhiErrSlope` | `0.35` | `HEURISTIC (unswept)` | overdispersion growth with empirical HPC error rate |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1137` | `kTauOffsetEc` | `4.5` | `HEURISTIC (unswept)` | BIC offset for conservative informative-site calling |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1138` | `kStopEditFrac` | `1e-5` | `HEURISTIC (unswept)` | self-stopping edit fraction after round >= 2 |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1204` | `kBatchReads` | `32768u` | `INFRA` | deterministic bounded-RAM output batch |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1381` | `kTileSize` | `2000` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:47` | `kMinK` | `15` | `HEURISTIC (unswept)` | minimum odd K for unique short-read anchoring |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:48` | `kCollisionTarget` | `1e-4` | `HEURISTIC (unswept)` | pairwise random-collision probability target |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:49` | `kSurvLogBudget` | `0.75` | `HEURISTIC (unswept)` | -ln(exp(-0.75)) survival budget across a K-mer |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:50` | `kApproxCov` | `30.0` | `HEURISTIC (unswept)` | nominal diploid coverage scale for G estimate |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:51` | `kMinGenome` | `1e6` | `HEURISTIC (unswept)` | baseline effective genome size for collision bound |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:52` | `kEpsFloor` | `1e-6` | `HEURISTIC (unswept)` | numerical floor preventing division by zero |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:71` | `kRefCorpusBases` | `10000000ULL` | `HEURISTIC (unswept)` | 10 Mb RLE corpus scale anchor |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:72` | `kMinW` | `17` | `HEURISTIC (unswept)` | dense window for small corpora |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:73` | `kMaxW` | `71` | `HEURISTIC (unswept)` | compact window ceiling for 3.1 Gb WGS |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:74` | `kWSlope` | `13.0` | `HEURISTIC (unswept)` | window growth per decade of corpus size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:75` | `kErrWBudget` | `0.45` | `HEURISTIC (unswept)` | inverse-error window scale for noisy reads |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:96` | `kBlockSlots` | `32` | `INFRA` | 32 * 2 bytes = 64-byte cache line |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:97` | `kSlotMask` | `kBlockSlots - 1` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:114` | `kSatMax` | `65535u` | `HEURISTIC (unswept)` | uint16_t saturation sentinel |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:127` | `kMinBlocks` | `4096` | `INFRA` | 256 KB minimum sketch size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:314` | `kExactCutoff` | `50000000ULL` | `INFRA` | exact every-k-mer sketch below 50 Mb RLE |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:337` | `N_SHARDS` | `64` | `INFRA` | 64 parallel disk-spilled index shards |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:338` | `N_SUB_BITS` | `12` | `INFRA` | 4096 radix buckets per shard for O(1) lookup |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:339` | `N_SUB` | `1ULL << N_SUB_BITS` | `INFRA` | radix sub-bucket count (2^N_SUB_BITS) |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:548` | `batch_size` | `64` | `INFRA` | CMS prefetch batch size (identical events for any capacity >= 1) |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:593` | `kStackCap` | `132` | `INFRA` | stack ring-buffer slots avoiding heap alloc for W <= 128 |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:710` | `kHistLen` | `65536` | `INFRA` | matches full uint16_t CMS counter range |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:796` | `kFlushBuf` | `2048` | `INFRA` | per-shard write batch buffer size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:847` | `kMinLowCopyOcc` | `4ULL` | `HARMLESS_FLAT (swept 0.5x/2x)` | ignore occ=2..3 shared random error k-mers on ultra-deep replicons |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:848` | `kLowCopyFracDen` | `16ULL` | `HARMLESS_FLAT (swept 0.5x/2x)` | <1/16 (6.25%) solid occ>=4 low-copy seeds (ignores ~3% 1-SNP error cluster while protecting >=800 bp unique flanks) |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:870` | `kRadix` | `256` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:1010` | `kPiece` | `1 << 20` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:67` | `kCgroupUnlimitedSentinel` | `1ULL << 60` | `INFRA` | filters Linux cgroup v1 unlimited sentinel values (~2^63) |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:212` | `kSpecK` | `21` | `INFRA / ACCURACY` | canonical HPC k-mer length (42 bits) |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:213` | `kMinLongReadBp` | `605u` | `INFRA / DOMAIN` | minimum contiguous ACGT span for long-read routing |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:214` | `kMinLongReadRle` | `250u` | `INFRA / DOMAIN` | minimum RLE length matching v10 read floor |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:215` | `kSpecMask` | `(1ULL << 42) - 1ULL` | `INFRA` | 42-bit 2-bit-encoded k-mer mask |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:216` | `kSubsampleMask` | `255ULL` | `INFRA` | default deterministic 1/256 hash subsample |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:217` | `kFlushRawCount` | `1ULL << 22` | `INFRA` | initial flush threshold (4M occs = 32 MiB) |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:218` | `kMinModeCov` | `4` | `HEURISTIC (unswept)` | skip c <= 3 error tail when finding solid peak |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:219` | `kMinSampUniq` | `16ULL` | `HEURISTIC (unswept)` | min distinct sampled k-mers before fallback |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:220` | `kTinyStoreRle` | `65536ULL` | `INFRA` | use exact stride=1 below 64k RLE tokens |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:221` | `kTinyRetryRle` | `1000000ULL` | `INFRA` | retry exact stride=1 if <16 distinct under 1M RLE |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:222` | `kMinEpsHpc` | `1e-5` | `INFRA / DOMAIN` | numeric lower bound matching polish.hpp |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:223` | `kMaxEpsHpc` | `0.25` | `INFRA / DOMAIN` | numeric upper bound matching polish.hpp |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:224` | `kDefaultEpsHpc` | `0.004` | `HEURISTIC (unswept)` | fallback when spectrum has < kMinSampUniq keys |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:225` | `kNoPeakEpsHpc` | `0.05` | `HEURISTIC (unswept)` | fallback when no solid peak exists at c >= 4 |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:226` | `kMaxSpecThreads` | `32` | `INFRA` | cap parallel spectrum workers (~1 GiB peak raw buffers) |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:169` | `kPhiBasePost` | `0.002` | `HEURISTIC (unswept)` | baseline Beta-Binomial overdispersion post-EC |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:170` | `kPhiSlopePost` | `0.35` | `HEURISTIC (unswept)` | overdispersion slope with post-EC error |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:171` | `kTauOffsetOvl` | `4.0` | `HEURISTIC (unswept)` | BIC offset for post-EC informative sites |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:172` | `kMatchLlr` | `0.788` | `HEURISTIC (unswept)` | log(0.99 / 0.45) approx base-3 match score |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:173` | `kDiffLlr` | `1.609` | `HEURISTIC (unswept)` | -log(0.20) mismatch/indel penalty |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:174` | `kResidAlpha` | `0.05` | `HEURISTIC (unswept)` | residual-error tail threshold for exact 0-mismatch check |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:230` | `kShortMinOvl` | `150` | `HEURISTIC (unswept)` | minimum exact-0-diff dead-end bridge overlap (RLE) |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:231` | `kShortMaxOvl` | `300` | `HEURISTIC (unswept)` | upper bound (already covered by main overlap discovery) |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:232` | `kShortEndWin` | `350` | `HEURISTIC (unswept)` | terminal RLE window scanned for dead-end anchors |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:454` | `kProtTol` | `60` | `HEURISTIC (unswept)` | protrusion tolerance (RLE tokens) for containment |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:489` | `kBin` | `200` | `HEURISTIC (unswept)` | chimera coverage-bin width (RLE tokens) |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:683` | `kDiagMergeTol` | `256` | `INFRA` | max tip-shift tolerance merging reciprocal votes on the same diagonal |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:987` | `kDiagMaxContRescuePasses` | `64` | `INFRA` | diagnostic guard only; breaks on n_new == 0 |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1056` | `kSpanTriFuzz` | `16` | `INFRA / TOLERANCE` | RLE end-clip slack (<< 171 bp alpha-sat monomer ~128 RLE) |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1239` | `kDeadW` | `19` | `HEURISTIC (unswept)` | local minimizer window for dead-end terminal slices |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1306` | `kMaxDeadKeyOcc` | `8` | `HEURISTIC (unswept)` | skip repetitive dead-end tips |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:116` | `kOneMinusEps` | `1.0 - 1e-6` | `INFRA` | numerical guard preventing log(0) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:254` | `kFieldScale` | `16.0` | `FLAT (swept)` | smooth saturation in nats (e^16 ~ 8.9e6 odds) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:255` | `kCouplingScale` | `16.0` | `FLAT (swept)` | matches kFieldScale (~19-hop BP reach at /b/ >= 8*ln(2)) |
| `src/carina/cpp/include/carina/v10/polish.hpp:62` | `kLocK` | `19` | `INFRA` | exact local seed length (38 bits) |
| `src/carina/cpp/include/carina/v10/polish.hpp:70` | `kStep` | `7` | `HEURISTIC (unswept)` | sparse local sampling stride inside anchored window |
| `src/carina/cpp/include/carina/v10/polish.hpp:241` | `kDbinShift` | `12u` | `INFRA` | 4096-bp spatial dirty-bin width |
| `src/carina/cpp/include/carina/v10/polish.hpp:242` | `kDbinPad` | `2` | `HEURISTIC (unswept)` | +/-16 kb re-alignment padding around edited bins |
| `src/carina/cpp/include/carina/v10/polish.hpp:249` | `kMaxRounds` | `3` | `INFRA` | maximum iterative polishing rounds |
| `src/carina/cpp/include/carina/v10/polish.hpp:250` | `kChunkMaxRle` | `450000000ULL` | `INFRA` | legacy refinement group width |
| `src/carina/cpp/include/carina/v10/polish.hpp:252` | `kWUnit` | `16u` | `HEURISTIC (unswept)` | fixed-point softmax responsibility unit |
| `src/carina/cpp/include/carina/v10/polish.hpp:253` | `kMaxInsRle` | `128u` | `HEURISTIC (unswept)` | max inserted RLE token length |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp:18` | `kVoteTile` | `uint32_t{1} << std::numeric_limits<uint16_t>::digits` | `INFRA` | 65,536-token tile storage partition (not an alignment/polish boundary) |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp:19` | `kCovShift` | `4u` | `INFRA` | 16-RLE-token raw-coverage bin width |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:58` | `kK` | `31` | `INFRA / DOMAIN` | - |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:59` | `kMask` | `(1ULL << 62) - 1ULL` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:62` | `kPiece` | `1 << 20` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/read_support.hpp:30` | `kWordsPerBlock` | `8` | `INFRA` | 8 * 8 bytes = 64-byte cache line (256 2-bit slots) |
| `src/carina/cpp/include/carina/v10/read_support.hpp:31` | `kSlotsPerBlock` | `256u` | `INFRA` | 2-bit counters per cache line |
| `src/carina/cpp/include/carina/v10/read_support.hpp:43` | `kMinBlocks` | `16384` | `INFRA` | 1 MiB minimum filter size |
| `src/carina/cpp/include/carina/v10/read_support.hpp:130` | `kK` | `31` | `INFRA / DOMAIN` | - |
| `src/carina/cpp/include/carina/v10/read_support.hpp:131` | `kMask` | `(1ULL << 62) - 1ULL` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/read_support.hpp:132` | `kMaxBytes` | `(size_t)8ULL << 30` | `INFRA` | memory ceiling for multi-gigabase genomes |
| `src/carina/cpp/include/carina/v10/run_length.hpp:22` | `kRows` | `256` | `INFRA (swept)` | lengths from here on share their frequencies |
| `src/carina/cpp/include/carina/v10/run_length.hpp:23` | `kShift` | `63` | `INFRA (swept)` | larger differences count as this one |
| `src/carina/cpp/include/carina/v10/run_length.hpp:24` | `kCols` | `2 * kShift + 1` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/run_length.hpp:25` | `kRead` | `16u` | `INFRA` | votes come in sixteenths of a read |
| `src/carina/cpp/include/carina/v10/run_length.hpp:50` | `kUnit` | `1048576.0` | `INFRA` | one nat in fixed point: sums do not depend on their order |
| `src/carina/cpp/include/carina/v10/run_length.hpp:116` | `kBlock` | `1ULL << 16` | `INFRA` | runs that one thread takes at a time |
| `src/carina/cpp/include/carina/v10/splice_layout.hpp:143` | `kProbeLens[3]` | `{49, 31, 19` | `HEURISTIC (unswept)` | descending exact anchor lengths |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:283` | `kHapmerStride` | `4.0` | `HEURISTIC (unswept)` | matches step=4 in count_seq_dual |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:1192` | `kModalityShrink` | `64.0` | `FLAT (swept)` | 4 * kCouplingScale; preserves exact 0.25*w on small weights |
| `src/carina/cpp/include/carina/v10/types.hpp:115` | `kResidualEps` | `0.0005` | `SWEPT (table 2.1)` | errors that correction left in the reads and the estimated rate does not show |
| `src/carina/cpp/include/carina/v10/types.hpp:146` | `BIN_MAGIC` | `0x43563130u` | `INFRA` | "CV10" |
| `src/carina/cpp/include/carina/v10/types.hpp:147` | `BIN_VERSION` | `4u` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:43` | `GZ_BUF_BYTES` | `1u << 20` | `INFRA` | 1 MiB zlib decompression buffer |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:44` | `LINE_BUF_BYTES` | `65536u` | `INFRA` | 64 KiB gz_readline scratch buffer |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:49` | `UL_MIN_K` | `19` | `HEURISTIC (unswept)` | Minimum odd HPC k-mer length for ONT error survival |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:50` | `UL_MAX_K` | `25` | `HEURISTIC (unswept)` | Maximum odd HPC k-mer length (50-bit exact key) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:51` | `UL_MINIMIZER_W` | `23` | `HEURISTIC (unswept)` | HPC winnowing window size (~2/(W+1) = 1/12 density) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:52` | `UL_SPACE_MULT` | `4ULL` | `HEURISTIC (unswept)` | Collision-free ratio 2*3^(K-1) >= 4 * total_hpc_bp |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:53` | `UL_MAX_OCC` | `2u` | `HEURISTIC (unswept)` | Keep unique (1n/2n) and sister-arm (2-copy) anchors only |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:54` | `UL_NUM_SHARDS` | `64u` | `INFRA` | Parallel radix shards for minimizer index build |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:55` | `UL_BKT_BITS` | `10` | `INFRA` | 1024 lookup buckets per shard (65536 total) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:56` | `UL_BKTS_PER_SHARD` | `1u << UL_BKT_BITS` | `INFRA` | Derived power-of-two bucket count per shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:57` | `UL_SHARD_SHIFT` | `58` | `INFRA` | Top 6 bits of 64-bit bijective hash select shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:58` | `UL_BKT_SHIFT` | `48` | `INFRA` | Next 10 bits select bucket within shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:59` | `UL_CHAIN_LOOKBACK` | `64` | `HEURISTIC (unswept)` | Predecessor window in collinear DP chaining |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:60` | `UL_MAX_GAP_HPC` | `12000` | `HEURISTIC (unswept)` | Maximum HPC gap between chained minimizers |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:61` | `UL_MIN_DRIFT_HPC` | `256` | `HEURISTIC (unswept)` | Minimum allowed /dq - dt/ indel slack |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:62` | `UL_DRIFT_DENOM` | `4` | `HEURISTIC (unswept)` | Fractional indel slack max(dq, dt) / 4 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:63` | `UL_GAP_PENALTY` | `1.0 / 16.0` | `HEURISTIC (unswept)` | Linear drift penalty per HPC bp (exact power of two) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:64` | `UL_MIN_CHAIN_HITS` | `4` | `HEURISTIC (unswept)` | Minimum collinear minimizers per anchored span |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:65` | `UL_MIN_SPAN_HPC` | `300` | `HEURISTIC (unswept)` | Minimum HPC span length for an anchored unitig |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:66` | `UL_MIN_UNIQ_HITS` | `2` | `HEURISTIC (unswept)` | Minimum unique (occ==1) minimizers to call an anchor |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:67` | `UL_DOM_MULT` | `3` | `HEURISTIC (unswept)` | Strict dominance ratio best >= 3*second + 1 (matches Trio) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:68` | `UL_MAX_BRIDGE_HOPS` | `8` | `HEURISTIC (unswept)` | Maximum consecutive 2n/repeat unitigs bridged per vote |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:69` | `UL_LINK_TOL_MIN_HPC` | `2048` | `HEURISTIC (unswept)` | Minimum coordinate tolerance across a graph link |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:70` | `UL_LINK_TOL_DENOM` | `2` | `HEURISTIC (unswept)` | Fractional tolerance (tail + head + ovl) / 2 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:71` | `UL_BATCH_READS` | `256u` | `INFRA` | Max reads per parallel UL mapping batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:72` | `UL_BATCH_BASES` | `32u << 20` | `INFRA` | Max bases (32 MiB) per parallel UL batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:75` | `HIC_K` | `31` | `HEURISTIC (unswept)` | Exact 62-bit canonical k-mer length (zero collisions) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:76` | `HIC_K_MASK` | `(1ULL << (2 * HIC_K)) - 1ULL` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:77` | `HIC_K_SHIFT` | `(HIC_K - 1) * 2` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:78` | `HIC_BKT_BITS` | `16` | `INFRA` | 65,536 sorted buckets matching TrioYakFilter layout |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:79` | `HIC_NUM_BKTS` | `1u << HIC_BKT_BITS` | `INFRA` | Derived power-of-two total bucket count (2^16) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:80` | `HIC_BKT_MASK` | `HIC_NUM_BKTS - 1ULL` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:81` | `HIC_NUM_SHARDS` | `64u` | `INFRA` | 64 parallel shards (1024 buckets per shard) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:82` | `HIC_SHARD_BKT_SHIFT` | `10` | `INFRA` | bkt >> 10 -> shard in [0, 63] |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:83` | `HIC_SHARDS_PER_PASS` | `8u` | `INFRA` | Bounds peak build RAM on multi-Gb diploid genomes |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:84` | `HIC_MULTIPASS_BP` | `500000000ULL` | `INFRA` | Use 8-pass shard build above 500 Mb total unitigs |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:85` | `HIC_UNITIG_CHUNK_BP` | `1u << 20` | `INFRA` | 1 MiB chunk size for parallel k-mer extraction |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:86` | `HIC_BATCH_PAIRS` | `16384u` | `INFRA` | Read pairs per parallel Hi-C mapping batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:87` | `HIC_DOM_MIN` | `2` | `HEURISTIC (unswept)` | Min best hits when competing unique unitig hits exist |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:88` | `HIC_DOM_MULT` | `3` | `HEURISTIC (unswept)` | Strict dominance ratio best >= 3*second + 1 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:958` | `OWNER_BITS` | `64u - (2u * HIC_K - HIC_BKT_BITS)` | `INFRA` | quotient-word low owner-id bit width (18 bits; Wide spillover above) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:959` | `OWNER_MASK` | `(uint32_t{1} << OWNER_BITS) - 1u` | `INFRA` | bitmask for low owner-id bits in quotient word |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1238` | `INVALID_PAIR` | `std::numeric_limits<uint64_t>::max()` | `INFRA` | - |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:18` | `kAnchor` | `2000` | `INFRA` | bases kept beside a guessed join to find it again after polishing |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:64` | `K` | `40` | `INFRA` | seed for that |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:390` | `kMinSegBp` | `605` | `INFRA` | minimum [ACGT] segment kept after N-run split (matches `GEOM_SPAN_BP`) |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:648` | `STROBE_RAW_SPAN` | `4.0 * (9.0 + 18.0 * 3.0) * (4.0 / 3.0)` | `DERIVED` | expected raw base span of a 4-strobe seed used to classify short vs long regimes (`< 1.8 * STROBE_RAW_SPAN`) |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:669` | `FAST_BITS` | `16` | `INFRA` | - |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:670` | `FAST_BKTS` | `1ULL << FAST_BITS` | `INFRA` | - |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:671` | `FAST_MASK` | `FAST_BKTS - 1ULL` | `INFRA` | - |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:693` | `kMaxYakLoadThreads` | `16` | `INFRA` | bounds concurrent per-bucket sort buffers (~42 MB/thread) on wide nodes |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:805` | `HIST_MAX` | `4096` | `INFRA` | - |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:896` | `HIST_MAX` | `4096` | `INFRA` | - |
| `src/carina/cpp/src/main.cpp:273` | `GEOM_SPAN_BP` | `605` | `INFRA` | minimum long-read span |
| `src/carina/cpp/src/main.cpp:423` | `kAutoExtMaxEpsHpc` | `0.005` | `CLIFF, OPEN` | empirical HPC error-rate routing boundary (measured HiFi `0.00011-0.00056`, high-accuracy R10.4.1 ONT *E. coli* CFT073 `0.00246`, noisy ONT `0.01025-0.02077`; actively routes CFT073 to v10: 38->18 ctgs, N50 5.23->4.27 Mb, QV 35.6->42.2) |
| `src/carina/cpp/src/main.cpp:433` | `kBranch2BytesPerBase` | `32ULL` | `INFRA / SCALING (measured 3-point fit)` | uncompacted Branch 2B memory budget (~31.7-33.4 B/base) |
| `src/carina/cpp/src/main.cpp:434` | `kRawStoreBytesPerBase` | `4ULL` | `INFRA / SCALING` | compact raw read buffer bytes/base above Pre-EC saturation |
| `src/carina/cpp/src/main.cpp:435` | `kActiveBytesPerBase` | `28ULL` | `INFRA / SCALING` | active EC/graph bytes/base after Pre-EC depth saturation |
| `src/carina/cpp/src/main.cpp:436` | `kPreEcSatCap` | `120ULL` | `DERIVED (4 * max_poa_depth)` | Branch 2B Pre-EC coverage saturation cap matching carina_ec_poa.hpp |
| `src/carina/cpp/include/carina/packed_runs.hpp:18` | `kRunLimit` | `65000u` | `INFRA` | matches PackedReadStore maximum single RLE run length |
| `src/carina/cpp/include/carina/packed_runs.hpp:163` | `slack` | `64` | `INFRA` | tail slots for overlapping 64-base SIMD run stores |
| `src/carina/cpp/include/carina/v10/read_support.hpp:145` | `batch` | `64` | `INFRA` | thread-local k-mer prefetch staging batch size |
| `src/carina/cpp/include/carina/v10/contact_information.hpp:151` | `inf` | `std::numeric_limits<uint64_t>::max()` | `INFRA` | Dijkstra unreachable sentinel |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:21` | `word_length` | `31` | `INFRA` | Canonical k-mer length matching read support index |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:43` | `k` | `word_length` | `INFRA` | Alias of word_length inside multiset difference |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:75` | `shard_bits` | `6` | `INFRA` | Top hash bits selecting shard (64 shards) |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:76` | `shards` | `size_t{1} << shard_bits` | `INFRA` | Shard table size (64) |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:77` | `width` | `64 - shard_bits` | `INFRA` | Remaining hash bits stored per shard (58) |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:78` | `shard_mask` | `(uint64_t{1} << width) - 1` | `INFRA` | Bitmask for lower 58 hash bits |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:83` | `per_line` | `64 / sizeof(uint64_t)` | `INFRA` | 64-byte cache-line entries per group (8) |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:88` | `bytes_per_entry` | `sizeof(uint64_t) + 2 * sizeof(Group) / per_line` | `INFRA` | Memory budget estimate per indexed key |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:94` | `alone` | `uint64_t{1} << 63` | `INFRA` | Flag bit marking a unique bit-filter occupant |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:191` | `starts` | `size_t{1} << 7` | `INFRA` | Maximum word starts per packed delta piece (128) |

*199 named constants.*

## 5. Unnamed Literals per File

Other than 0, 1 and 2, without comments, strings, preprocessor lines and the rows of table 4.

| File | Occurrences |
|---|---:|
| `src/carina/cpp/include/carina/v10/copy_flow.hpp` | 23 |
| `src/carina/cpp/include/carina/v10/edit_band.hpp` | 20 |
| `src/carina/cpp/include/carina/v10/edit_distance.hpp` | 18 |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp` | 43 |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp` | 203 |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp` | 122 |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp` | 24 |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp` | 119 |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp` | 16 |
| `src/carina/cpp/include/carina/v10/polish.hpp` | 66 |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp` | 14 |
| `src/carina/cpp/include/carina/v10/primary_walks.hpp` | 5 |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp` | 28 |
| `src/carina/cpp/include/carina/v10/read_support.hpp` | 42 |
| `src/carina/cpp/include/carina/v10/run_length.hpp` | 10 |
| `src/carina/cpp/include/carina/v10/splice_layout.hpp` | 25 |
| `src/carina/cpp/include/carina/v10/string_graph.hpp` | 99 |
| `src/carina/cpp/include/carina/v10/types.hpp` | 30 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp` | 31 |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp` | 1 |
| `src/carina/cpp/include/carina/packed_runs.hpp` | 67 |
| `src/carina/cpp/include/carina/carina_ext_store.hpp` | 119 |
| `src/carina/cpp/src/main.cpp` | 36 |
| `src/carina/cpp/include/carina/v10/contact_information.hpp` | 1 |
| `src/carina/cpp/include/carina/v10/exit_paths.hpp` | 0 |
| `src/carina/cpp/include/carina/v10/origin.hpp` | 5 |
| `src/carina/cpp/include/carina/v10/read_choice.hpp` | 17 |

*Total: 1184.*

## 6. Unnamed Algorithmic Constants of the Other Stages

| File | Line(s) | Literal(s) | Role | Class |
|---|---|---|---|---|
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp` | 360,757,1033 | `128`, `clamp(2*med_occ, 64, 256)` (reads), `512` (contigs) | How many places of a frequent seed are kept | `SENSITIVE (measured)` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp` | 1135,1136,1137,1138 | `0.002`, `0.35`, `4.5`, `1e-5` | Overdispersion, offset of the test for informative sites, stopping of the read correction | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp` | 1690,1743,1745,1755 | `11/20`, `7/10`, `1/4` | Vote shares in the read correction | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp` | 176,267,269 | `6*eps + 0.015`, `4*p0 + 0.002`, `eps + 0.0005` | Widest divergence of an overlap, alternative hypothesis | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp` | 230,231,232,1239 | `150`, `300`, `350`, `19` | Search for short exact overlaps at dead ends | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp` | 770,1399 | `-3` per observation, `[-30, -3]` | When two reads contradict each other | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp` | 222,223,224,225 | `1e-5`, `0.25`, `0.004`, `0.05` | Bounds and fallbacks of the error rate | `INFRA / DOMAIN` |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp` | 49,54,59 | `4 ln 2`, `c / ln 2`, `2 c / ln 2` | Clear parental evidence; Poisson boundaries between one, two and more copies (before the flow only, by the parental filter) | `DERIVED` |
| `src/carina/cpp/src/main.cpp` | 588,594 | `0.04`, `0.05` | Bimodal HiFi+ONT fallback guard (>= 5% long-read bases at >= 4% base error routes unlabeled HiFi+ONT mixtures to Branch 2B; bypassed when `--primary`/`--unphased-joins` requested) | `CLIFF, OPEN (moving from >0.02 to >=0.04/5% switched CFT073 onto v10; temporary until unified ONT+HiFi engine)` |
| `src/carina/cpp/src/main.cpp` | 686 | `0.5 x 4 ln 2` | Evidence at which a read gets a parental label before overlapping | `CLIFF, OPEN (inherited; c2 -> c3 moves chr20 NGA50 24.06/33.89 -> 20.79/24.30 Mb)` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp` | 63 | `1/16` | Chaining of ultra-long reads | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/v10/string_graph.hpp` | 914,915 | `16,384`, `4,096`, `1/4` | Contigs that give the provisional single-copy depth for the parental filter; the flow does not use it | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/v10/string_graph.hpp` | 2260 | `16` | Caps on Hi-C and ultra-long evidence at a junction | `HEURISTIC (unswept: no such reads among the open sets)` |
| `src/carina/cpp/include/carina/v10/string_graph.hpp` | 2971 | `16` | Cap on parental evidence for unitig haplotype owner | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_ext_graph.hpp` | 1903,1904,1905 | `-8`, `-10`, `-2`, `4 - min(2, run difference)` | Scores of an alignment between a read and a contig in polishing and consensus (`pol_align_rle_pair`; nothing else in this file is used by the long-read engine) | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/carina_ext_graph.hpp` | 1964,2116,2171,2203 | `3500`, `240`, `0.16`, `2.5 x error`, `0.78` | Longest stretch between seeds, widest band, lowest identity of such an alignment | `HEURISTIC (unswept)` |
| `src/carina/cpp/include/carina/v10/origin.hpp` | 322 | `HIC_K` (31 bp/bit) | Contact-to-sequence base resolution exchange rate in `Table::weight` | `HEURISTIC (unswept)` |
