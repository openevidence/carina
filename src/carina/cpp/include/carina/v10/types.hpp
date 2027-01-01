#pragma once

#include "carina/common.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/v10/first_reading.hpp"
#include "carina/v10/length_law.hpp"
#include "carina/v10/site_law.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// Frozen data contract connecting error correction, overlap discovery,
// polishing, the unified phased string graph, and long-range phasing/GFA I/O.
// All parallel stages populate disjoint slices or thread-local buffers merged
// in strict canonical total order for bit-exact 1t == 8t == 32t determinism.
// =============================================================================

struct Key128 {
    uint64_t hi = 0;
    uint64_t lo = 0;
    inline bool operator==(const Key128& o) const noexcept { return hi == o.hi && lo == o.lo; }
    inline bool operator!=(const Key128& o) const noexcept { return !(*this == o); }
    inline bool operator<(const Key128& o) const noexcept { return (hi != o.hi) ? (hi < o.hi) : (lo < o.lo); }
};

inline uint64_t mix_key128(const Key128& k) noexcept {
    uint64_t x = carina::splitmix64(k.lo ^ 0x9E3779B97F4A7C15ULL);
    return carina::splitmix64(x ^ (k.hi + 0x517CC1B727220A95ULL));
}

// Compact canonical dovetail overlap edge in HPC (RLE) coordinates (u < v).
struct OvlEdge {
    uint32_t u = 0;
    uint32_t v = 0;
    int32_t u_beg = 0;
    int32_t u_end = 0;
    int32_t v_beg = 0;   // coordinates on oriented v (reverse-complemented if rc())
    int32_t v_end = 0;
    uint32_t flags = 0;  // bit 0: rc, bit 1: u_suffix (u -> v oriented)
    uint16_t n_sub = 0, n_gap = 0; // substitutions and gaps of any length between the ends
    int16_t n_psv_agree = 0;
    int16_t n_psv_dis = 0;
    float score = 0.0f;
    float j_llr = 0.0f;  // signed coalescent LLR (0 when 0 shared informative sites)
    float places = 0.0f; // how often the shared sequence occurs in the reads: count of its third rarest seed
    float unlike = 0.0f; // what the differences say against a join (nats)

    inline bool rc() const noexcept { return (flags & 1u) != 0; }
    inline bool u_suffix() const noexcept { return (flags & 2u) != 0; }
};

// Of a frequent seed the index keeps some places only. Of the reads that overlap a read end by `from` to `to` tokens it
// therefore lists a share.
struct ListedShare {
    uint32_t end = 0; // 2 * read: right end, 2 * read + 1: left end
    float from = 0.0f, to = 0.0f, share = 0.0f;
};

// Contained-read anchor onto its best containing read (for layout-anchored polishing).
struct ContAnchor {
    uint32_t parent = UINT32_MAX;
    int32_t p_beg = 0;   // HPC start on parent
    int32_t p_end = 0;   // HPC end on parent
    uint8_t rc = 0;      // 1 if child matches parent in reverse complement
    uint8_t _pad[3] = {0, 0, 0};
};

// Where one read begins on another, in homopolymer runs, and whether it is its reverse complement that lies there.
struct ReadPlace {
    int32_t code = 0;
    ReadPlace() = default;
    ReadPlace(int32_t start, bool turned) : code(2 * start + (turned ? 1 : 0)) {}
    int32_t start() const noexcept { return code >> 1; }
    bool turned() const noexcept { return (code & 1) != 0; }
};
// The same seen from the read that lies there; both lengths in homopolymer runs.
static inline ReadPlace seen_from_other(ReadPlace p, int32_t length, int32_t other) noexcept {
    return {p.turned() ? other - length + p.start() : -p.start(), p.turned()};
}

struct RepulsivePair {
    uint32_t lo = 0;
    uint32_t hi = 0;
    float llr = 0.0f;    // negative log-odds of same haplotype
    ReadPlace hi_on_lo = {};
};

struct EcStats {
    bool ok = true;
    int rounds_run = 0;
    uint64_t total_reads = 0;
    uint64_t bases_changed = 0;
    uint64_t informative_sites = 0;
    uint64_t judged_again = 0;
    uint64_t reads_cut = 0;       // to the piece that other reads confirm
    double emp_eps_hpc = 0.002;
    double wall_s = 0.0;
    SiteLaw sites;      // what variants and repeated errors look like in the reads as they were read
    LengthLaws lengths; // and where they differ in length
    FirstReading first; // what was read where they were changed
};

constexpr double kResidualEps = 0.0005; // errors that correction left in the reads and the estimated rate does not show
// Evidence (nats) of one informative site at which two corrected reads agree, or differ, that they are of one copy, or not.
static inline double nats_per_site(double eps_post) {
    const double differ = 2.0 * (eps_post + kResidualEps);
    return std::log((1.0 - std::min(0.5, differ)) / std::max(1e-6, differ));
}

struct OvlGraph {
    bool ok = true;
    uint32_t n_reads = 0;
    std::vector<OvlEdge> dovetails;
    std::vector<RepulsivePair> repulsive_pairs;
    std::vector<uint8_t> is_contained;
    std::vector<ContAnchor> cont_parent;
    struct Contained { uint32_t read = 0, in = 0, middle = 0; bool operator==(const Contained&) const = default; }; // a contained read, one of the graph that holds it, and the token of its forward strand at which the middle lies
    std::vector<Contained> containers;   // by contained read
    std::vector<uint8_t> k_loc;          // 1 = haploid/hom, 2+ = locally polymorphic
    std::vector<float> hap_depth;
    std::vector<float> tot_depth;
    std::vector<float> compat_depth;
    std::vector<float> span_compat_depth;
    std::vector<float> med_kmer_occ;
    std::vector<ListedShare> listed;     // sorted by read end; none where the index lists every overlap
    double idx_med_occ = 0.0;
    double emp_eps_post = 0.0005;
    uint32_t seed = 0;                   // seed length (HPC tokens): the shortest sequence by which two reads are found
    uint64_t n_cross_cut = 0;
    uint64_t n_cont_rescued = 0;         // saved by non-transitive containment rule
    double wall_s = 0.0;

    static constexpr uint32_t BIN_MAGIC = 0x43563130u; // "CV10"
    static constexpr uint32_t BIN_VERSION = 6u;

    bool write_bin(const std::string& path) const {
        FILE* fp = std::fopen(path.c_str(), "wb");
        if (!fp) return false;
        auto wr = [&](const void* p, size_t sz, size_t n) -> bool {
            return n == 0 || std::fwrite(p, sz, n, fp) == n;
        };
        uint32_t hdr[4] = {BIN_MAGIC, BIN_VERSION, n_reads, seed};
        uint64_t cnts[6] = {
            (uint64_t)dovetails.size(),
            (uint64_t)repulsive_pairs.size(),
            n_cross_cut, n_cont_rescued,
            (uint64_t)containers.size(),
            (uint64_t)listed.size()
        };
        double dbl[2] = {idx_med_occ, emp_eps_post};
        bool good = wr(hdr, 4, 4) && wr(cnts, 8, 6) && wr(dbl, 8, 2);
        if (good) good = wr(dovetails.data(), sizeof(OvlEdge), dovetails.size());
        if (good) good = wr(repulsive_pairs.data(), sizeof(RepulsivePair), repulsive_pairs.size());
        if (good) good = wr(containers.data(), sizeof(containers[0]), containers.size());
        if (good) good = wr(listed.data(), sizeof(ListedShare), listed.size());
        if (good && n_reads > 0) {
            good = wr(is_contained.data(), 1, n_reads)
                && wr(cont_parent.data(), sizeof(ContAnchor), n_reads)
                && wr(k_loc.data(), 1, n_reads)
                && wr(hap_depth.data(), sizeof(float), n_reads)
                && wr(tot_depth.data(), sizeof(float), n_reads)
                && wr(compat_depth.data(), sizeof(float), n_reads)
                && wr(med_kmer_occ.data(), sizeof(float), n_reads);
        }
        bool cl = (std::fflush(fp) == 0) && (std::fclose(fp) == 0);
        return good && cl;
    }

    bool read_bin(const std::string& path) {
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) return false;
        auto rd = [&](void* p, size_t sz, size_t n) -> bool {
            return n == 0 || std::fread(p, sz, n, fp) == n;
        };
        uint32_t hdr[4] = {};
        uint64_t cnts[6] = {};
        double dbl[2] = {};
        if (!rd(hdr, 4, 4) || hdr[0] != BIN_MAGIC || hdr[1] != BIN_VERSION || !rd(cnts, 8, 6) || !rd(dbl, 8, 2)) {
            std::fclose(fp);
            return false;
        }
        n_reads = hdr[2];
        seed = hdr[3];
        n_cross_cut = cnts[2];
        n_cont_rescued = cnts[3];
        idx_med_occ = dbl[0];
        emp_eps_post = dbl[1];
        dovetails.resize((size_t)cnts[0]);
        repulsive_pairs.resize((size_t)cnts[1]);
        containers.resize((size_t)cnts[4]);
        listed.resize((size_t)cnts[5]);
        is_contained.resize(n_reads);
        cont_parent.resize(n_reads);
        k_loc.resize(n_reads);
        hap_depth.resize(n_reads);
        tot_depth.resize(n_reads);
        compat_depth.resize(n_reads);
        med_kmer_occ.resize(n_reads);
        bool good = rd(dovetails.data(), sizeof(OvlEdge), dovetails.size())
                 && rd(repulsive_pairs.data(), sizeof(RepulsivePair), repulsive_pairs.size())
                 && rd(containers.data(), sizeof(containers[0]), containers.size())
                 && rd(listed.data(), sizeof(ListedShare), listed.size());
        if (good && n_reads > 0) {
            good = rd(is_contained.data(), 1, n_reads)
                && rd(cont_parent.data(), sizeof(ContAnchor), n_reads)
                && rd(k_loc.data(), 1, n_reads)
                && rd(hap_depth.data(), sizeof(float), n_reads)
                && rd(tot_depth.data(), sizeof(float), n_reads)
                && rd(compat_depth.data(), sizeof(float), n_reads)
                && rd(med_kmer_occ.data(), sizeof(float), n_reads);
        }
        std::fclose(fp);
        ok = good;
        return good;
    }
};

// Reads per read length over one copy of a sequence, and over all copies at one locus.
struct LocusScale {
    double depth = 0.0, locus = 0.0;
    bool operator==(const LocusScale&) const = default;
};

// Unitig-graph view exported to ONT-UL (--ul) and Hi-C (--h1/--h2) phasing hooks.

enum class CopyClass : uint8_t {
    ONE_N = 1,
    TWO_N = 2,
    REPEAT = 3
};

struct UnitigView {
    int32_t id = 0;
    std::string seq;
    std::vector<uint32_t> read_ids;  // global PackedReadStore IDs (canonical orientation bit in read_rc)
    std::vector<uint8_t> read_rc;
    float mean_depth = 1.0f;
    float mean_mocc = 0.0f;
    CopyClass copy_class = CopyClass::ONE_N;
    bool is_circular = false;
    int64_t est_bp = 0;
};

struct UnitigLink {
    int32_t from_ou = 0; // 2*uid + dir (0='+', 1='-')
    int32_t to_ou = 0;
    int32_t ovl_bp = 0;
};

struct UnitigGraphView {
    std::vector<UnitigView> unitigs;
    std::vector<UnitigLink> links;
    double est_1n_depth = 15.0;
};

// Unified phasing evidence: L_cis = L_trio + L_hic + L_ul + L_graph.
struct UnitigPairVote {
    int32_t u = 0;   // canonical unitig id (u < v)
    int32_t v = 0;
    float weight = 0.0f; // > 0 means cis (same phase), < 0 means trans
    uint32_t support = 0;
};

struct BridgeVote {
    int32_t h_ou = 0; // oriented unitig between the two ways; -1 where they overlap each other
    int32_t in_ou = 0;
    int32_t out_ou = 0;
    float weight = 0.0f;
    uint32_t support = 0;
};

struct PhaseEvidence {
    std::vector<UnitigPairVote> hic_contacts;     // undirected cis contact counts / log-odds
    std::vector<UnitigPairVote> hic_raw_contacts; // directed mate-order (u1, u2, support) raw mapped Hi-C pairs for multi-scale re-pooling
    std::vector<BridgeVote> ul_paths;             // oriented (in_ou -> h_ou -> out_ou) UL threading votes
    uint64_t n_ul_reads_mapped = 0;
    uint64_t n_hic_pairs_mapped = 0;
    uint64_t n_hic_contact_edges_raw = 0;
    bool has_ul() const noexcept { return !ul_paths.empty(); }
    bool has_hic() const noexcept { return !hic_contacts.empty(); }
};

// Per-contig read layout for layout-anchored polishing.
struct LayoutRead {
    uint32_t rid = 0;
    int32_t c_beg = 0;
    int32_t c_end = 0;
    uint8_t rc = 0;
    uint8_t is_contained = 0;
    uint8_t _pad[2] = {0, 0};
};

struct ContigLayout {
    std::vector<LayoutRead> reads;
};

struct GfaSeg {
    std::string name;
    std::string seq;
    float depth = 1.0f;
    uint8_t copy_class = 1;
    int8_t hap = -1; // -1 = omit hp:i:, else 0 (shared/unphased), 1 (hap1), 2 (hap2)
};

struct GfaAlign {
    std::string seg;
    uint64_t pos = 0;
    char orient = '+';
    const std::string* read = nullptr; // its name
    uint32_t r_beg = 0;
    uint32_t r_end = 0;
};

struct GfaLink {
    std::string from;
    char f_ori = '+';
    std::string to;
    char t_ori = '+';
    int ovl_bp = 0;
};

// Reads that a consensus takes: of two that differ nothing tells which one is wrong.
inline constexpr uint32_t kConsensus = 3u;

struct ContigRecord {
    std::string name;
    std::string seq;
    bool is_circular = false;
    int dosage = 1;
    double mean_depth = 1.0;
    int n_templates = 0;
    int64_t source = -1;       // in a haplotype file: its index among all contigs
    bool turned = false;       // and whether it stands here the other way round
};

// Where two walks were joined although nothing told which of the two ways on belongs to which (the haplotypes of a
// homozygous stretch without parental, long-range or contact evidence). The join lies between two reads of a contig: the
// last one before and the first one after the stretch that belong to one haplotype. Both walks of a place share its id.
// `loop`: a repeat longer than the reads that one chromosome passes twice, because otherwise a circle would be left over.
struct UnphasedJoin {
    uint32_t id = 0, left = 0, right = 0;
    bool loop = false;
};

// A stretch of a contig. Polishing changes the length of a contig and may turn it round; the sequence at either end of the
// stretch is kept so that it can be found again.
struct ContigPlace {
    uint32_t id = 0; // of the guessed join that lies there
    bool loop = false;
    size_t contig = 0;
    int64_t beg = 0, end = 0, contig_len = 0;
    std::string at_beg, at_end;
};

// A stretch of a contig that a primary contig follows. Where it goes on in another contig, or comes from one, the change
// lies somewhere within the place at that end.
struct PrimaryPiece {
    size_t contig = 0;
    bool turned = false; // followed from right to left
    ContigPlace left, right;
    bool again = false;  // the next piece follows because the chromosome seems to pass a repeat twice
};

struct AssemblyOutput {
    std::vector<ContigRecord> all_contigs;
    std::vector<ContigRecord> primary_contigs;
    std::vector<std::vector<PrimaryPiece>> primary_walks; // parallel to primary_contigs
    std::vector<ContigRecord> hap1_contigs;
    std::vector<ContigRecord> hap2_contigs;
    int inferred_ploidy = 0; // data-driven ploidy (0=no contigs, 1=haploid, 2=diploid, 3=triploid, 4=tetraploid, 6=hexaploid, ...)
    std::vector<std::vector<ContigRecord>> haplotypes; // P phased haplotype sets (hap1..hapP)
    std::vector<uint8_t> all_contig_hap; // parallel to all_contigs: 1..P for unique 1n owner, 0 for shared/unphased
    std::vector<ContigLayout> all_layouts;
    std::vector<uint8_t> all_owner_confident; // parallel to all_contigs: 1 if dosage=1 owner cleared |score| >= thr
    std::vector<GfaSeg> gfa_segs;
    std::vector<GfaLink> gfa_links;
    std::vector<UnphasedJoin> unphased_joins;

    uint64_t n_non_contained = 0;
    uint64_t n_dovetail_edges = 0;
    uint64_t n_irred_edges = 0;
    uint64_t n_raw_unitigs = 0;
    uint64_t n_unitigs_dropped = 0;   // artefacts: unitigs no walk uses
    uint64_t n_junctions_settled = 0; // places where two walks meet and were told apart
    uint64_t n_dropped_bp = 0;
    uint64_t n_dup_1n_checked = 0; // non-bridge backbone reads shared across dosage=1 hap1/hap2 contigs
    uint64_t n_circular = 0;
    double est_1n_depth = 0.0;
    double depth_drift = 0.0; // by how much the coverage changes along the genome: the logarithm of the deepest place against the shallowest
    double wall_s = 0.0;
};

} // namespace carina::v10
