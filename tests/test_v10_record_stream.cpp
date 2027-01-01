// Compare packed run boundaries and every minimizer with their direct definitions.
#include "carina/v10/hpc_seed.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace packed_runs_test {

inline void expect(const carina::RLESeq& r, const std::string& seq) {
    if (r.raw_len != static_cast<int>(seq.size()) || r.bases.size() != r.runs.size()) {
        throw std::runtime_error("incorrect run vector lengths");
    }
    size_t k = 0;
    for (size_t i = 0; i < seq.size();) {
        const size_t first = i++;
        while (i < seq.size() && seq[i] == seq[first] && i - first < 65000) ++i;
        if (k >= r.bases.size() || r.bases[k] != seq[first] || r.runs[k] != i - first) {
            throw std::runtime_error("incorrect run contents");
        }
        ++k;
    }
    if (k != r.bases.size()) throw std::runtime_error("extra run");
}

inline void run(const std::string& dir) {
    carina::RLESeq r;
    std::vector<uint8_t> packed;
    auto check = [&](const std::string& s, bool vary_count) {
        const uint32_t n = static_cast<uint32_t>(s.size());
        const uint32_t count = carina_ext::pack_dna_2bit(s, packed);
        if (n % 4) packed.back() |= static_cast<uint8_t>(255u << (2 * (n % 4)));
        auto p = std::make_unique<uint8_t[]>(packed.size());  // exactly sized for sanitizer checks
        if (n) std::memcpy(p.get(), packed.data(), packed.size());
        const auto reverse = carina::revcomp(s);
        auto both = [&](uint32_t recorded) {
            carina_ext::packed_runs::decode<false>(p.get(), n, recorded, r);
            expect(r, s);
            carina_ext::packed_runs::decode<true>(p.get(), n, recorded, r);
            expect(r, reverse);
        };
        both(count);
        if (vary_count) {
            both(0);
            both(count + 1);
            if (count) both(count - 1);
        }
    };
    for (unsigned n = 0; n <= 8; ++n) {
        for (unsigned mask = 0; mask < (1u << (2 * n)); ++mask) {
            std::string s;
            for (unsigned j = 0; j < n; ++j) s += "ACGT"[(mask >> (2 * j)) & 3u];
            check(s, true);
        }
    }
    std::mt19937 rng(83651);
    std::vector<std::string> special{"", "T", "AACA", "TTGAAAACGGTTCTA"};
    for (size_t n : {9, 10, 11, 12, 255, 256, 257, 64996, 64997, 64999, 65000,
                     65001, 65535, 65536, 65537, 130000, 130001, 300000}) {
        std::string s(n, 'T');
        for (char& c : s) c = "ACGT"[rng() & 3u];
        check(s, true);
        for (size_t i = 0; i < 4; ++i) {
            special.push_back(std::string(i, 'C') + std::string(n, 'G') + "TCA");
            check(special.back(), true);
        }
    }
    // Exercise each pattern of eight run boundaries through complete blocks,
    // and all possible offsets from a reverse partial byte.
    for (unsigned mask = 0; mask < 256; ++mask) {
        std::string s = "A";
        for (unsigned j = 0; j < 8; ++j) {
            for (unsigned k = 0; k < 64; ++k) {
                char x = s.back();
                if ((mask >> (k % 8)) & 1u) x = x == 'A' ? 'C' : 'A';
                s += x;
            }
            check(s, true);
            check(carina::revcomp(s), true);
            s.append(j, 'G');
        }
    }
    for (size_t n = 0; n <= 512; ++n) {
        std::string s(n, 'A');
        for (char& c : s) c = "ACGT"[rng() % 4];
        check(s, true);
    }
    carina_ext::PackedReadStore store;
    if (!store.open_for_write(dir + "/runs.bin")) throw std::runtime_error("store open");
    for (const auto& s : special) store.append_seq(s, 0, 0, false, carina_ext::fast_hash_seq128(s));
    if (!store.finalize_and_mmap(false)) throw std::runtime_error("store map");
    std::vector<uint32_t> order(special.size());
    std::iota(order.begin(), order.end(), 0u);
    std::shuffle(order.begin(), order.end(), rng);
    for (uint32_t i : order) {
        store.decode_rle(i, r);
        expect(r, special[i]);
        store.decode_rle_rc(i, r);
        expect(r, carina::revcomp(special[i]));
    }
}

} // namespace packed_runs_test

namespace {
using carina::v10::HpcIndex;
using carina::v10::HpcMin;
using carina::v10::Key128;

struct Token {
    HpcMin min;
    unsigned rank;

    auto priority() const { return std::tie(rank, min.hash, min.key, min.pos); }
};

unsigned code(char c) {
    switch (c) {
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 0;
    }
}

// Build both strands from scratch, with no lookup table or rolling state.
Token word(const HpcIndex& index, const std::string& s, uint32_t pos) {
    auto make = [&](bool reverse) {
        Key128 key{};
        for (int j = 0; j < index.K; ++j) {
            const unsigned x = reverse ? 3 - code(s[pos + index.K - 1 - j]) : code(s[pos + j]);
            key.hi = (key.hi << 2) | (key.lo >> 62);
            key.lo = (key.lo << 2) | x;
        }
        return key;
    };
    const Key128 f = make(false), r = make(true);
    const auto key = std::min(f, r);
    const auto hash = carina::v10::mix_key128(key);
    const auto count = index.cms.query(hash);
    unsigned rank = 0;
    if (hash & index.sketch_mask) rank = 250;
    else if (count > index.tier0_max) rank = std::bit_width(count);
    else if (count < index.min_tier0) rank = 200;
    const uint8_t tier = rank == 0 ? 0 : rank == 250 ? 3 : rank == 200 ? 2 : 1;
    return {{key, hash, pos, static_cast<uint8_t>(r < f), tier}, rank};
}

uint64_t verify(const HpcIndex& index, const std::string& s) {
    std::vector<Token> tokens;
    for (uint32_t i = 0; i + index.K <= s.size(); ++i) tokens.push_back(word(index, s, i));
    std::vector<HpcMin> got(2);  // The output must be cleared even for an empty query.
    index.extract_minimizers(s, got);
    const size_t width = std::min(tokens.size(), static_cast<size_t>(index.W));
    std::vector<HpcMin> expected;
    uint32_t last = UINT32_MAX;
    size_t run_beg = 0;
    auto flush_str = [&]() {
        if (expected.size() - run_beg > static_cast<size_t>(index.soft_keep)) {
            expected[run_beg + 1] = expected.back();
            expected.resize(run_beg + 2);
        }
    };
    for (size_t end = width; width && end <= tokens.size(); ++end) {
        size_t best = end - width;
        for (size_t i = best + 1; i < end; ++i) {
            if (tokens[i].priority() < tokens[best].priority()) best = i;
        }
        const auto& x = tokens[best].min;
        if (x.pos == last) continue;
        if (expected.size() > run_beg && !(expected[run_beg].key == x.key)) {
            flush_str();
            run_beg = expected.size();
        }
        expected.push_back(x);
        last = x.pos;
    }
    flush_str();
    if (expected.size() != got.size()) throw std::runtime_error("minimizer count mismatch");
    for (size_t i = 0; i < expected.size(); ++i) {
        const auto& x = expected[i];
        const auto& y = got[i];
        if (x.pos != y.pos || x.hash != y.hash || x.key != y.key || x.ori != y.ori || x.tier != y.tier) {
            throw std::runtime_error("incorrect window minimum");
        }
    }
    return width ? tokens.size() - width + 1 : 0;
}

uint64_t check_windows() {
    HpcIndex index;
    std::mt19937 rng(16671);
    uint64_t checked = 0;
    for (bool filled : {false, true}) {
        if (filled) {
            index.cms.init_for_events(1);
            const std::array<uint16_t, 12> values{0, 1, 1, 2, 4, 5, 16, 64, 133, 255, 1024, 65535};
            for (auto& c : index.cms.cells) c = values[rng() % values.size()];
        }
        for (int k = 1; k <= 63; ++k) for (int stride : {1, 2, 4, 8}) {
            index.K = k;
            index.sketch_mask = stride - 1;
            index.min_tier0 = 1 + (k % 2);
            index.tier0_max = 4;
            std::vector<std::string> cases{"", std::string(k - 1, 'A'), std::string(k, 'T'),
                                           std::string(k + 1, 'G'), std::string(k + 166, 'A')};
            std::string bytes(k + 141, 'N');
            for (char& c : bytes) c = static_cast<char>(rng() % 256);
            cases.push_back(bytes);
            for (int n : {17, 84, 146, 292}) {
                std::string u(k + n - 1, 'C');
                for (char& c : u) c = "acgtACGT"[rng() % 8];
                cases.push_back(u);
            }
            std::string z;
            for (int j = 0; j < k + 155; ++j) z += "AT"[j % 2];
            cases.push_back(z);
            std::string block(19, 'G');
            for (char& c : block) c = "ACGT"[rng() % 4];
            z = block + carina::revcomp(block);
            cases.push_back(z + z + z + z + z);
            for (int w : {1, 2, 3, 7, 53, 130, 131, 257}) {
                index.W = w;
                for (const auto& r : cases) {
                    checked += verify(index, r);
                    checked += verify(index, carina::revcomp(r));
                }
            }
        }
    }
    index.K = 7;
    index.W = 65;
    index.sketch_mask = 0;
    std::string flat(71100, 'A');
    auto hash = word(index, flat, 0).min.hash;
    for (size_t i = 0; i + 7 <= flat.size(); ++i) index.cms.add(hash);
    if (index.cms.query(hash) != UINT16_MAX) throw std::runtime_error("counter saturation");
    checked += verify(index, flat);
    index.drop_sketch();
    std::vector<HpcMin> v;
    try {
        index.extract_minimizers("", v);
    } catch (const std::logic_error&) {
        return checked;
    }
    throw std::runtime_error("query after dropping sketch");
}
} // namespace

int main() {
    const char* dir = std::getenv("CARINA_TEST_TMP");
    packed_runs_test::run(dir && *dir ? dir : ".");
    const auto n = check_windows();
    // Mid-read kRunLimit (65,000) boundary stress across prefix/suffix lengths (guards blocks() carry < kRunLimit - 64).
    {
        std::mt19937_64 erng(9);
        carina::RLESeq er, ew;
        std::vector<uint8_t> pk;
        std::string sfx;
        for (int i = 0; i < 400; ++i) sfx += "ACGT"[erng() & 3u];
        auto ref_dec = [](const std::string& s, carina::RLESeq& o) {
            o.bases.clear(); o.runs.clear();
            for (char c : s) {
                if (!o.bases.empty() && o.bases.back() == c && o.runs.back() < 65000u) ++o.runs.back();
                else { o.bases.push_back(c); o.runs.push_back(1); }
            }
        };
        for (int L : {64900,64931,64935,64936,64937,64959,64960,64961,64990,64995,64996,64997,64998,64999,65000,65001,65002,65003,65004,65005,65008,65023,65024,65025,65040,65062,65063,65064,65065,65100,129990,130000,130001,130020,130070}) {
            for (int p = 0; p < 70; p += (p < 9 ? 1 : 7)) {
                for (int q : {0,1,2,3,4,5,60,61,63,64,65,66,130,197}) {
                    std::string s = sfx.substr(200, (size_t)p) + std::string((size_t)L, (p & 1) ? 'G' : 'T') + sfx.substr(0, (size_t)q);
                    const uint32_t c = carina_ext::pack_dna_2bit(s, pk);
                    auto e = std::make_unique<uint8_t[]>(pk.size());
                    std::memcpy(e.get(), pk.data(), pk.size());
                    carina_ext::packed_runs::decode<false>(e.get(), (uint32_t)s.size(), c, er);
                    ref_dec(s, ew);
                    if (er.bases != ew.bases || er.runs != ew.runs) throw std::runtime_error("mid-read long-run fwd mismatch");
                    auto t = carina::revcomp(s);
                    carina_ext::packed_runs::decode<true>(e.get(), (uint32_t)s.size(), c, er);
                    ref_dec(t, ew);
                    if (er.bases != ew.bases || er.runs != ew.runs) throw std::runtime_error("mid-read long-run rc mismatch");
                }
            }
        }
    }
    std::cout << "Verified packed runs and " << n << " windows\n";
}
