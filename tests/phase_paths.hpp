// Native graph fixtures use HandMade from the enclosing test driver.
// Each slow comparison enumerates the physical states independently.
#pragma once

#include "carina/carina_ext_store.hpp"
#include "carina/common.hpp"
#include "carina/v10/contact_information.hpp"
#include "carina/v10/copy_flow.hpp"
#include "carina/v10/origin.hpp"
#include "carina/v10/polish.hpp"
#include "carina/v10/read_choice.hpp"
#include "carina/v10/string_graph.hpp"
#include "carina/v10/types.hpp"
#include "carina/v10/ul_hic_hooks.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace phase_contract {
static inline void phase_check(bool ok, const char* expr, int line) {
    if (!ok) { std::cerr << "phase_paths check failed at L" << line << ": " << expr << "\n"; std::exit(1); }
}
#define CARINA_PHASE_CHECK(x) ::phase_contract::phase_check(static_cast<bool>(x), #x, __LINE__)
namespace forced {
// All incoming and outgoing copy counts fixed at one. Three of the
// four possible arcs give a unique perfect matching at that position.
using namespace carina::v10;
static int run() {
    constexpr int n = 4;
    HandMade g("fixed", 3 * n - 1, false);
    auto& e = *g.eng;
    e.walks_known = true;
    e.mean_read_rle = 1500;
    for (int i = 0; i < n; ++i) g.ovl.repulsive_pairs.push_back({uint32_t(2 * i), uint32_t(2 * i + 1), -100.f, {}});
    for (int i = 2 * n; i < 3 * n - 1; ++i) g.copies(i, 2);
    int length[] = {0, 0, 0}, bad[] = {0, 0, 0}, closed[] = {0, 0, 0}, failed = 0;
    for (int mode = 0; mode < 3; ++mode)
        for (int loc = 0; loc < n - 1; ++loc)
            for (int hub = 0; hub < 4; ++hub)
                for (int missing = 0; missing < 2; ++missing)
                    for (int code = 0; code < (1 << (n - 1)); ++code) {
                        auto h = e;
                        auto unit = [&](int i, int d) { return 2 * i + (d ^ ((code >> i) & 1)); };
                        for (int i = 0; i < n - 1; ++i) {
                            int r = 2 * (2 * n + i);
                            if (i != loc && (hub & (1 << (i - (i > loc))))) {
                                for (int a = 0; a < 2; ++a) {
                                    h.add_u_edge(2 * unit(i, a), r, 3000);
                                    h.add_u_edge(r, 2 * unit(i + 1, a), 3000);
                                }
                            } else
                                for (int a = 0; a < 2; ++a)
                                    for (int b = 0; b < 2; ++b) {
                                        if (i == loc && a != b && a == missing) continue;
                                        h.add_u_edge(2 * unit(i, a), 2 * unit(i + 1, b), 3000);
                                    }
                        }
                        auto add = [&](int i, int j, int wrong) {
                            for (int a = 0; a < 2; ++a)
                                h.mapped_hic.push_back({unit(i, a), unit(j, a ^ wrong), 16.f, 16u});
                        };
                        if (mode == 0) add(0, n - 1, 0);
                        if (mode == 1) {
                            for (int i = 0; i < n; ++i)
                                for (int j = i + 1; j < n; ++j)
                                    if (!(i == loc && j == loc + 1)) add(i, j, 0);
                        }
                        if (mode == 2) add(loc, loc + 1, 1);
                        AssemblyOutput out;
                        h.settle_all_junctions(out);
                        std::set<int> lanes;
                        bool ok = true;
                        for (int i = 0; i < n; ++i)
                            for (int a = 0; a < 2; ++a) {
                                int u = h.uf.find(unit(i, a));
                                lanes.insert(u);
                                int x = mode == 0 ? 0 : mode == 1 ? 0 : loc;
                                if (mode == 0 && i != n - 1) continue;
                                if (mode == 2 && i != loc + 1) continue;
                                ok = ok && u == h.uf.find(unit(x, a));
                            }
                        ++length[mode];
                        if (lanes.size() != 2) ++closed[mode];
                        if (lanes.size() != 2 || !ok) {
                            if (!bad[mode]++)
                                std::cerr << "first mode=" << mode << " loc=" << loc << " hub=" << hub
                                          << " code=" << code << " missing=" << missing << " lanes=" << lanes.size()
                                          << "\n";
                            ++failed;
                        }
                    }
    for (int m = 0; m < 3; ++m)
        std::cout << m << " cases=" << length[m] << " wrong=" << bad[m] << " lost=" << closed[m] << "\n";
    return failed > 0;
}
} // namespace forced

namespace chain {
// A pair of one-copy paths. Every connection between consecutive arms
// has two admissible matchings, either through a shared repeat or directly.
// Test all connected spanning contact graphs and choices of gauge;
// the exact optimum has every contact satisfied. Connectivity of the
// contact graph need not agree with the physical ordering of the loci.
using namespace carina::v10;
static int run() {
    constexpr int n = 4;
    HandMade g("order", 3 * n - 1, false);
    auto& e = *g.eng;
    e.walks_known = true;
    e.mean_read_rle = 1500;
    for (int i = 0; i < n; ++i) g.ovl.repulsive_pairs.push_back({uint32_t(2 * i), uint32_t(2 * i + 1), -30.f, {}});
    for (int i = 2 * n; i < 3 * n - 1; ++i) g.copies(i, 2);
    for (int paired : {0, 1}) {
        int errors[3] = {}, missed[3] = {}, cases[3] = {}, budget = 0;
        for (int mask = 1; mask < 64; ++mask) {
            int known = 1;
            for (int r = 0; r < n; ++r) {
                int p = 1;
                for (int i = 0; i < n; ++i)
                    for (int j = i + 1; j < n; ++j, p <<= 1)
                        if (p & mask) {
                            const int both = (1 << i) | (1 << j);
                            if (known & both) known |= both;
                        }
            }
            if (known != (1 << n) - 1) continue;
            for (int code = 0; code < (1 << (n - 1)); ++code)
                for (int shape : {0, 1, 2}) {
                    auto h = e;
                    auto node = [&](int i, int bit) { return 2 * (2 * i + bit); };
                    for (int i = 0; i < n - 1; ++i) {
                        int hub = 2 * (2 * n + i);
                        if (shape == 1 || (shape == 2 && (i & 1))) {
                            for (int a = 0; a < 2; ++a) {
                                h.add_u_edge(node(i, a), hub, 3000);
                                h.add_u_edge(hub, node(i + 1, a), 3000);
                            }
                        } else
                            for (int a = 0; a < 2; ++a)
                                for (int b = 0; b < 2; ++b) h.add_u_edge(node(i, a), node(i + 1, b), 3000);
                    }
                    const auto left = [&](int i) { return (code >> i) & 1; };
                    int flag = 1;
                    for (int i = 0; i < n; ++i)
                        for (int j = i + 1; j < n; ++j, flag <<= 1)
                            if (mask & flag) {
                                for (int a = 0; a <= paired; ++a) {
                                    int u = node(i, left(i) ^ a) / 2, v = node(j, left(j) ^ a) / 2;
                                    h.mapped_hic.push_back({u, v, 16.f, 16u});
                                }
                            }
                    AssemblyOutput out;
                    h.settle_all_junctions(out);
                    std::set<int> owners;
                    bool ok = true;
                    for (int i = 0; i < n; ++i)
                        for (int a = 0; a < 2; ++a) {
                            const int u = node(i, left(i) ^ a) / 2, v = node(0, left(0) ^ a) / 2;
                            ok = ok && h.uf.find(u) == h.uf.find(v);
                            owners.insert(h.uf.find(u));
                        }
                    if (owners.size() != 2)
                        ++missed[shape];
                    else if (!ok) {
                        if (!budget++)
                            std::cerr << "wrong: mask=" << mask << " code=" << code << " shape=" << shape
                                      << " paired=" << paired << "\n";
                        ++errors[shape];
                    }
                    ++cases[shape];
                }
        }
        for (int i = 0; i < 3; ++i)
            if (missed[i] || errors[i] || !cases[i]) return 1;
        for (int i = 0; i < 3; ++i)
            std::cout << paired << " " << i << " trials=" << cases[i] << " missing=" << missed[i]
                      << " wrong=" << errors[i] << "\n";
    }
    return 0;
}
} // namespace chain

namespace spur {
// A jointly observed pair of molecules distinguishes the two routes
// at a complete junction.  Another arm shares a neighbour, but cannot
// be the complementary traversal: the opposite side is empty, or the
// whole spur has only one copy.  A distant pair to that unrelated arm
// cannot overrule the true local order by declaring them opposites.
using namespace carina::v10;
static int run() {
    HandMade g("spur", 8, false);
    auto& e = *g.eng;
    e.walks_known = true;
    e.mean_read_rle = 1500;
    for (int a : {0, 2}) g.ovl.repulsive_pairs.push_back({uint32_t(a), uint32_t(a + 1), -100.f, {}});
    g.copies(4, 2);
    g.copies(6, 2);
    int failed[3] = {}, calls[3] = {}, split[3] = {};
    for (int mode = 0; mode < 3; ++mode)
        for (int side = 0; side < 2; ++side)
            for (int arm = 0; arm < 2; ++arm)
                for (int reverse = 0; reverse < 2; ++reverse)
                    for (int flip = 0; flip < 2; ++flip)
                        for (int direct = 0; direct < 2; ++direct) {
                            auto h = e;
                            auto at = [&](int i, int lane) { return 2 * i + (lane ^ (i ? flip : 0)); };
                            auto edge = [&](int u, int v) {
                                if (reverse)
                                    h.add_u_edge((v * 2) ^ 1, (u * 2) ^ 1, 3000);
                                else
                                    h.add_u_edge(u * 2, v * 2, 3000);
                            };
                            for (int i : {0, 1})
                                if (direct) {
                                    for (int j : {0, 1}) edge(at(0, i), at(1, j));
                                } else {
                                    edge(at(0, i), 4);
                                    edge(4, at(1, i));
                                }
                            if (mode) {
                                int src = mode == 1 ? 6 : 7;
                                for (int u : {at(side, arm), 5}) {
                                    if (side)
                                        edge(u, src);
                                    else
                                        edge(src, u);
                                }
                            }
                            for (int i : {0, 1}) h.mapped_hic.push_back({at(0, i), at(1, i), 16.f, 16u});
                            h.mapped_hic.push_back({at(1 - side, arm), 5, 128.f, 128u});
                            AssemblyOutput out;
                            h.settle_all_junctions(out);
                            ++calls[mode];
                            bool correct = true;
                            std::set<int> owners;
                            for (int i : {0, 1}) {
                                int a = h.uf.find(at(0, i)), b = h.uf.find(at(1, i));
                                owners.insert(a);
                                owners.insert(b);
                                correct = correct && a == b;
                            }
                            if (owners.size() != 2) ++split[mode];
                            if (!correct || owners.size() != 2) {
                                if (!failed[mode]++)
                                    std::cerr << "bad " << mode << " " << side << " " << arm << " " << reverse
                                              << " " << flip << " " << direct << "\n";
                            }
                        }
    for (int m = 0; m < 3; ++m)
        std::cout << "shape=" << m << " calls=" << calls[m] << " wrong=" << failed[m] << " lost=" << split[m]
                  << "\n";
    return (failed[0] + failed[1] + failed[2]) != 0;
}
} // namespace spur

namespace symmetric {
// Two equal indirect paths are jointly as informative as one direct
// comparison of twice their weight.  A tie has no phase confidence;
// a stronger conflicting path determines the order but stays reported.
using namespace carina::v10;
static int run() {
    HandMade g("contrast", 8, false);
    auto& e = *g.eng;
    e.walks_known = true;
    e.mean_read_rle = 1500;
    g.copies(6, 2);
    std::array<int, 6> order{0, 1, 2, 3, 4, 5};
    int cases[4] = {}, bad[4] = {}, mis[4] = {};
    do {
        for (int flip = 0; flip < 2; ++flip)
            for (int m = 0; m < 4; ++m) {
                int w[] = {0, 16, 16, 32};
                auto h = e;
                for (int a : {0, 1}) {
                    h.add_u_edge(2 * order[a], 12, 3000);
                    h.add_u_edge(12, 2 * order[2 + a], 3000);
                    h.add_u_edge(14, 2 * order[4 + a], 3000);
                    h.mapped_hic.push_back({order[a], order[2 + (a ^ flip)], 16.f, 16u});
                    if (m) {
                        h.mapped_hic.push_back({order[a], order[4 + a], float(w[m]), (uint32_t)w[m]});
                        h.mapped_hic.push_back(
                            {order[2 + (a ^ flip)], order[4 + (a ^ (m >= 2))], float(w[m]), (uint32_t)w[m]});
                    }
                }
                AssemblyOutput out;
                h.settle_all_junctions(out);
                ++cases[m];
                bool correct = true;
                int reports = 0;
                for (const auto& a : out.unphased_joins)
                    reports += a.left == uint32_t(order[0]) || a.left == uint32_t(order[1]);
                for (int a : {0, 1})
                    correct = correct && h.uf.find(order[a]) == h.uf.find(order[2 + (a ^ flip ^ (m == 3))]);
                if (!correct) {
                    if (!bad[m]++)
                        std::cerr << "mode=" << m << " orientation=" << flip << " labels=" << order[0] << order[1]
                                  << order[2] << order[3] << order[4] << order[5] << "\n";
                }
                mis[m] += reports != (m >= 2 ? 2 : 0);
            }
    } while (std::next_permutation(order.begin(), order.end()));
    int wrong = 0;
    for (int i = 0; i < 4; ++i) {
        std::cout << "strength=" << i << " calls=" << cases[i] << " wrong=" << bad[i] << " confidence=" << mis[i]
                  << "\n";
        wrong += bad[i] + mis[i];
    }
    return wrong != 0;
}
} // namespace symmetric

namespace internal_choices {
// Refining a walk is not new evidence. With tied likelihoods, a pair of
// internal switches must leave every backbone continuation untouched, while
// the report must name both uncertain links at each exposed switch. Reverse
// the names, orientations, input order and edge order independently.
using Edge = std::pair<int32_t, int32_t>;
static Edge key(int32_t a, int32_t b) { return std::minmax(a, b); }
static bool refine_case(int n, int flags, int vote, bool crossing, int& circular, int& missed) {
    const int length = n + 1;
    HandMade g("refined", 2 * length, false);
    auto& e = *g.eng;
    e.walks_known = true;
    e.mean_read_rle = 1500.0;
    e.unitigs.resize(2);
    e.alive_u.assign(2, 1);
    e.u_adj.assign(4, {});
    e.uf.init(2);
    auto read = [&](int path, int i) { return path * length + i; };
    auto port = [&](int path, int i, int dir) { return 2 * read(path, i) + dir; };
    for (int d : {0, 1}) {
        const int side = d ^ ((flags >> 2) & 1);
        auto& u = e.unitigs[side];
        const bool rc = flags & (1 << d);
        u.onodes.clear();
        u.ovls.assign(n, 3000);
        for (int i = 0; i < length; ++i) u.onodes.push_back(port(d, rc ? n - i : i, (int)rc));
        e.recompute_unitig_stats(u);
    }
    std::set<Edge> expected;
    for (int i = 0; i < n; ++i) {
        const int j = crossing ? n - i - 1 : i;
        const int x = port(0, i, 0), y = port(0, i + 1, 1);
        const int a = port(1, j, 0), b = port(1, j + 1, 1);
        for (const auto& link : {key(x, b), key(y, a)}) e.possible.push_back({link, 3000, 0, 0.0f});
        const bool change = !crossing && vote < 0;
        expected.insert(key(x, change ? b : y));
        expected.insert(key(a, change ? y : b));
    }
    if (flags & 8) std::reverse(e.possible.begin(), e.possible.end());
    e.lift_choices();
    std::vector<int32_t> belong(2 * length, -1);
    for (const auto& u : e.unitigs)
        if (u.alive)
            for (int x : u.onodes) belong[x >> 1] = u.id;
    for (int i = 0; i < length; ++i) {
        g.ovl.repulsive_pairs.push_back({(uint32_t)read(0, i), (uint32_t)read(1, i), -30.f, {}});
        if (!vote || !i) continue;
        for (int d : {0, 1}) {
            const int a = belong[read(d, i - 1)], b = belong[read(d ^ (vote < 0), i)];
            if (a != b) e.mapped_hic.push_back({std::min(a, b), std::max(a, b), 20.f, 20u});
        }
    }
    carina::v10::AssemblyOutput out;
    e.settle_all_junctions(out);
    std::multiset<int> recovered;
    std::set<Edge> chosen;
    int open = 0;
    for (const auto& u : e.unitigs)
        if (u.alive) {
            ++open;
            if (u.is_circular) ++circular;
            for (int r : u.onodes) recovered.insert(r >> 1);
            for (size_t i = 1; i < u.onodes.size(); ++i) chosen.insert(key(u.onodes[i - 1], u.onodes[i] ^ 1));
        }
    bool ok = open == 2 && chosen == expected && recovered.size() == belong.size();
    for (size_t i = 0; i < belong.size(); ++i)
        if (recovered.count((int)i) != 1) ok = false;
    if (!crossing && !vote && (int)out.unphased_joins.size() != 2 * n) {
        ++missed;
        ok = false;
    }
    return ok;
}
static int run() {
    int failed = 0, loops = 0, missing = 0, n = 0;
    for (int flags = 0; flags < 16; ++flags) {
        for (int k : {1, 2, 3})
            for (int vote : {-1, 0, 1}) {
                failed += !refine_case(k, flags, vote, false, loops, missing);
                ++n;
            }
        failed += !refine_case(2, flags, -1, true, loops, missing);
        ++n;
    }
    std::cerr << "Refinements: " << n << " cases " << failed << " pairing/reporting failures " << loops
              << " artificial circles " << missing << " missed reports\n";
    return (failed || loops) ? 1 : 0;
}
} // namespace internal_choices

namespace independent_blocks {
using namespace carina::v10;
using Table = std::array<int, 4>;
static void require(bool x, const char* why) {
    if (!x) throw std::logic_error(why);
}
static int run() {
    const int blocks = 33;
    UnitigGraphView g;
    std::mt19937_64 rng(8873001);
    for (int b = 0; b < blocks; ++b) {
        int h = 5 * b;
        for (int i = 0; i < 5; ++i) {
            UnitigView z;
            z.id = h + i;
            z.copy_class = i ? CopyClass::ONE_N : CopyClass::TWO_N;
            for (int j = 0; j < 1000; ++j) z.seq += "ACGT"[rng() % 4];
            g.unitigs.push_back(std::move(z));
        }
        for (int s : {1, 2}) {
            g.links.push_back({2 * (h + s), 2 * h, 100});
            g.links.push_back({2 * h, 2 * (h + s + 2), 100});
        }
    }
    std::vector<Table> t = {{960, 40, 40, 960}};
    for (int i = 1; i < blocks; ++i) {
        Table x{};
        if (i <= 2)
            x = i == 1 ? Table{400, 200, 200, 100} : Table{100, 400, 25, 100};
        else
            for (int j = 0; j < (32 << (i % 3)); ++j) {
                int r = rng() % 3 ? 0 : 1, c = rng() % 3 ? 1 : 0;
                ++x[2 * r + c];
            }
        t.push_back(x);
    }
    auto run = [&](int positive, int noise) {
        std::ofstream a(test_tmp_dir() + "/phase_a.fq"), b(test_tmp_dir() + "/phase_b.fq");
        std::uint64_t n = 0;
        auto put = [&](std::ofstream& f, int i, int p) {
            f << "@" << n << "\n"
              << g.unitigs.at(i).seq.substr(p % 851, 150) << "\n+\n"
              << std::string(150, 'I') << "\n";
        };
        for (int k = 0; k < blocks; ++k)
            if (k ? noise : positive)
                for (int j = 0; j < 4; ++j)
                    for (int l = 0; l < t[k][j]; ++l) {
                        put(a, 5 * k + 1 + j / 2, 17 * l + 3 * j);
                        put(b, 5 * k + 3 + (j & 1), 197 * l + 5 * j);
                        ++n;
                    }
        a.close();
        b.close();
        require(a && b, "pair write");
        PhaseEvidence ev;
        require(align_hic_to_graph({test_tmp_dir() + "/phase_a.fq"}, {test_tmp_dir() + "/phase_b.fq"}, g, ev, 4),
                "mapping failed");
        require(ev.n_hic_pairs_mapped == n, "not all records mapped");
        std::vector<double> contrast(blocks), mass(blocks);
        for (auto x : ev.hic_contacts) {
            auto z = x.u / 5;
            require(x.v / 5 == z, "records crossed blocks");
            mass[z] += x.weight;
            contrast[z] += ((x.u ^ x.v) & 1) ? -x.weight : x.weight;
        }
        int live = 0, incorrect = 0, exact = 0;
        for (int i = 1; i < blocks; ++i) {
            live += mass[i] > 0;
            incorrect += contrast[i] != 0;
            exact += (i <= 2 && contrast[i] != 0);
        }
        std::cout << positive << ' ' << noise << " n=" << n << " planted=" << contrast[0] << " nonzero=" << live
                  << " false_sign=" << incorrect << " independent=" << exact << '\n';
        require(live == 0, "contact weight leaked into a separate chromosome");
        return std::pair{contrast[0], incorrect};
    };
    auto a = run(0, 1), b = run(1, 0), c = run(1, 1);
    return int(a.second != 0 || b.first <= 0 || c.first <= 0 || c.second != 0);
}
} // namespace independent_blocks

namespace direction {
using namespace carina::v10;
static void demand(bool x, const char* why) {
    if (!x) throw std::logic_error(why);
}
static int run() {
    std::mt19937_64 rng(613168);
    std::array<std::string, 4> s;
    for (int i = 0; i < 4; i += 2) {
        for (int j = 0; j < 6000; ++j) s[i] += "ACGT"[rng() % 4];
        s[i + 1] = s[i];
        for (size_t j = 50; j < s[i + 1].size(); j += 100) s[i + 1][j] = s[i + 1][j] == 'G' ? 'A' : 'G';
    }
    int wrong = 0, miss = 0, invalid = 0;
    for (int real : {0, 1})
        for (int reverse : {0, 1})
            for (int strand : {0, 1}) {
                std::vector<ContigRecord> first, second;
                for (int i = 0; i < 4; ++i) {
                    ContigRecord r;
                    r.name = "b" + std::to_string(i);
                    r.seq = s[i];
                    r.dosage = 1;
                    ((i == 0 || i == 3) ? first : second).push_back(std::move(r));
                }
                std::ofstream a(test_tmp_dir() + "/phase_direction_a.fq"),
                    b(test_tmp_dir() + "/phase_direction_b.fq");
                size_t n = 0;
                for (int d : {0, 1})
                    for (int x : {0, 1})
                        for (int y : {0, 1}) {
                            const int count = real ? (x == y ? 475 : 25) : 10 * (x == d ? 9 : 1) * (y == d ? 9 : 1);
                            for (int j = 0; j < count; ++j) {
                                auto pa = s[x].substr(rng() % (s[x].size() - 150), 150);
                                auto pb = s[2 + y].substr(rng() % (s[2 + y].size() - 150), 150);
                                if (d != reverse) std::swap(pa, pb);
                                if ((n % 2) && strand) pa = carina::revcomp(pa);
                                if (((n + 1) % 2) && strand) pb = carina::revcomp(pb);
                                auto put = [&](std::ofstream& f, const std::string& r) {
                                    f << "@" << n << "\n" << r << "\n+\n" << std::string(150, 'I') << "\n";
                                };
                                put(a, pa);
                                put(b, pb);
                                ++n;
                            }
                        }
                a.close();
                b.close();
                demand(a && b, "bad write");
                HicGlobalPhaseStats st;
                demand(phase_haplotypes_with_hic({test_tmp_dir() + "/phase_direction_a.fq"},
                                                 {test_tmp_dir() + "/phase_direction_b.fq"}, first, second,
                                                 1 + 3 * strand, &st),
                       "phase failed");
                if (st.n_hic_pairs_mapped != n || st.n_allelic_edges != 2) ++invalid;
                if (real) {
                    bool pure = (first.size() == 2 && second.size() == 2);
                    int p = 0;
                    for (const auto& f : first) p += (f.seq == s[0] || f.seq == s[2]);
                    miss += !st.signal_passed || !pure || p == 1;
                } else
                    wrong += st.signal_passed || st.n_contigs_flipped;
                std::cout << real << reverse << strand << " actual=" << st.n_hic_pairs_mapped
                          << " edges=" << st.n_contact_edges << " flagged=" << st.signal_passed
                          << " flips=" << st.n_contigs_flipped << "\n";
            }
    std::cout << "invalid=" << invalid << " wrong=" << wrong << " missing=" << miss << "\n";
    return int(wrong || miss || invalid);
}
} // namespace direction

namespace arm_tables {
using namespace carina::v10;
using Four = std::array<long long, 4>;
static uint64_t choose(int n, int k) {
    if (k < 0 || k > n) return 0;
    uint64_t t = 1;
    for (int j = 1; j <= k; ++j) t = t * (n - j + 1) / j;
    return t;
}
static long double prob(Four f, int adjust) {
    auto [a, b, c, d] = f;
    return (long double)choose(a + b, a + adjust) * choose(c + d, c - adjust) / choose(a + b + c + d, a + c);
}
static origin::Stratum table(Four x) {
    origin::Stratum ret;
    for (int i = 0; i < 4; ++i) ret.cell[i / 2][i % 2] = x[i];
    return ret;
}
static origin::Table pack(Four a, Four b) { return {{table(a), table(b)}}; }
static Four turn(Four x) { return {x[1], x[0], x[3], x[2]}; }
static Four tran(Four x) { return {x[0], x[2], x[1], x[3]}; }
static int run() {
    int checked = 0, claims = 0;
    long double worst = 0;
    std::vector<Four> rows;
    for (int a = 0; a <= 7; ++a)
        for (int b = 0; a + b <= 7; ++b)
            for (int c = 0; a + b + c <= 7; ++c)
                for (int d = 0; a + b + c + d <= 7; ++d) rows.push_back({a, b, c, d});
    for (auto a : rows)
        for (auto b : rows) {
            const auto t = pack(a, b);
            long double p = 0;
            int R = 0;
            for (int i = -7; i <= 7; ++i) {
                p += prob(a, i) * prob(b, -i);
                if (prob(a, i) > 0) ++R;
                if (prob(b, i) > 0) ++R;
            }
            --R;
            CARINA_PHASE_CHECK(p > 0 && R == int(t.possibilities()));
            long double g = -std::log(p * R);
            worst = std::max(worst, std::abs(t.gain() - g));
            const auto f = pack(turn(a), turn(b)), v = pack(tran(a), tran(b)), z = pack(b, a);
            CARINA_PHASE_CHECK(t.gain() == f.gain() && t.gain() == v.gain() && t.gain() == z.gain());
            const auto n = t.size();
            if (!n) continue;
            double sd = 0;
            long double phi = 0;
            auto w = t.weight(n, 31, phi, sd);
            CARINA_PHASE_CHECK(std::abs(w) == std::llround(std::max(0.L, g - std::log((long double)n)) * 31 / std::log(2.L)));
            CARINA_PHASE_CHECK(w == -f.weight(n, 31, phi, sd) && w == v.weight(n, 31, phi, sd) &&
                   w == z.weight(n, 31, phi, sd));
            CARINA_PHASE_CHECK(std::abs(phi) <= 1 && std::isfinite(sd));
            ++checked;
            claims += w != 0;
        }
    CARINA_PHASE_CHECK(worst < 8192 * std::numeric_limits<long double>::epsilon());
    auto wt = [](const origin::Table& t) {
        long double phi;
        double z;
        return t.weight(t.size(), 31, phi, z);
    };
    CARINA_PHASE_CHECK(wt(pack({810, 90, 90, 10}, {10, 90, 90, 810})) == 0);
    CARINA_PHASE_CHECK(wt(pack({900, 0, 0, 900}, {0, 900, 900, 0})) == 0);
    CARINA_PHASE_CHECK(wt(pack({9000000, 1, 1, 20}, {0, 0, 0, 90000})) > 0);
    CARINA_PHASE_CHECK(wt(pack({20, 0, 0, 20}, {0, 1, 1, 0})) > 0);
    CARINA_PHASE_CHECK(wt(pack({20, 0, 0, 20}, {0, 1, 1, 0})) == -wt(pack({0, 20, 20, 0}, {1, 0, 0, 1})));
    std::cout << "exact " << checked << " worst " << (double)worst << " informative " << claims << '\n';
    return 0;
}
} // namespace arm_tables

namespace signed_fit {
using namespace carina::v10;
using std::int64_t;
using std::int8_t;
using std::size_t;
using std::uint64_t;
using std::vector;

namespace {

// Materialize every descendant set and enumerate every cut from scratch.
static origin::Assignment slow(const vector<int8_t>& before, const vector<origin::Link>& edges) {
    const size_t n = before.size();
    auto x = before;
    vector<size_t> at(n);
    vector<std::set<size_t>> nodes(n);
    for (size_t i = 0; i < n; ++i) {
        at[i] = i;
        nodes[i].insert(i);
    }
    for (const auto& e : edges) {
        const auto i = at[e.u], j = at[e.v];
        if (i == j) continue;
        auto merged = nodes[i];
        const int sign = e.weight * x[e.u] * x[e.v] > 0 ? 1 : -1;
        for (auto u : nodes[j]) {
            merged.insert(u);
            x[u] *= sign;
        }
        for (auto u : merged) at[u] = nodes.size();
        nodes.push_back(std::move(merged));
    }
    for (;;) {
        size_t k = nodes.size();
        int64_t best = 0;
        for (size_t i = 0; i < nodes.size(); ++i) {
            int64_t score = 0;
            for (const auto& e : edges) {
                if (nodes[i].count(e.u) != nodes[i].count(e.v)) score += e.weight * x[e.u] * x[e.v];
            }
            if (score < best) {
                best = score;
                k = i;
            }
        }
        if (best == 0) break;
        for (auto u : nodes[k]) x[u] *= -1;
    }
    auto result = x;
    for (size_t i = 0; i < n; ++i) {
        at[i] = *nodes[at[i]].begin();
        result[i] *= x[at[i]] * before[at[i]];
    }
    return {result, at};
}

static void forests(std::mt19937_64& rng) {
    for (size_t rep = 0; rep < 3000; ++rep) {
        const size_t n = rep % 19;
        vector<int8_t> side;
        origin::Weights w;
        for (size_t i = 0; i < n; ++i) {
            side.push_back((rng() & 1) ? 1 : -1);
            for (size_t j = 0; j < i; ++j)
                if (rng() % 5 <= rep % 5) w[{j, i}] = (int64_t)(rng() % 11) - 5;
        }
        const auto e = origin::ordered(w);
        const auto fast = origin::fit(side, e), plain = slow(side, e);
        CARINA_PHASE_CHECK(fast.sign == plain.sign && fast.anchor == plain.anchor);
        for (auto& s : side) s *= -1;
        const auto opposite = origin::fit(side, e);
        for (size_t i = 0; i < n; ++i) CARINA_PHASE_CHECK(opposite.sign[i] == -fast.sign[i]);
    }
    bool failed = false;
    try {
        (void)origin::fit({1, -1}, {{0, 1, INT64_MIN}});
    } catch (const std::overflow_error&) {
        failed = true;
    }
    CARINA_PHASE_CHECK(failed);
}

struct Runs {
    size_t size() const { return 4; }
    void decode_rle(uint32_t, carina::RLESeq& r) const { r.runs = {2, 4, 8, 16, 32}; }
    void decode_rle_rc(uint32_t, carina::RLESeq& r) const { r.runs = {32, 16, 8, 4, 2}; }
};
static void ends() {
    Runs store;
    for (uint32_t flags = 0; flags < 4; ++flags)
        for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b) {
                AssemblyOutput o;
                o.all_layouts.resize(2);
                o.all_contigs.resize(2);
                auto& lhs = o.all_layouts[0].reads;
                auto& rhs = o.all_layouts[1].reads;
                // Place read 0 rightmost on the left piece; read 1 leftmost on the right.
                lhs.push_back({2, 0, 20, 0, 0, {}});
                lhs.push_back({0, 12, 30, (uint8_t)a, 0, {}});
                rhs.push_back({1, 0, 18, (uint8_t)b, 0, {}});
                rhs.push_back({3, 10, 42, 0, 0, {}});
                OvlGraph g;
                g.dovetails.push_back({0, 1, 2, 5, 0, 3, flags});
                const auto w = origin::terminals(o, g, store).span;
                const bool same = (flags & 1) == (uint32_t)(a != b);
                const bool leave = ((flags >> 1) == (uint32_t)(a == 0));
                if (same && leave)
                    CARINA_PHASE_CHECK(w.size() == 1 && w.at({1, 2}) == ((flags & 1) ? 56 : 35));
                else
                    CARINA_PHASE_CHECK(w.empty());
                o.all_contigs[0].is_circular = true;
                CARINA_PHASE_CHECK(origin::terminals(o, g, store).span.empty());
                o.all_contigs[0].is_circular = false;
                o.all_contigs[0].dosage = 2;
                CARINA_PHASE_CHECK(origin::terminals(o, g, store).span.empty());
                o.all_contigs[0].dosage = 1;
                rhs.push_back({0, 0, 30, 0, 0, {}});
                CARINA_PHASE_CHECK(origin::terminals(o, g, store).span.empty());
            }
}

// All extra traversals are fixed. Each first traversal alone may be exchanged.
// On a bipartite port graph (all forward) compare to every integral solution.
static void covers(std::mt19937_64& rng) {
    for (int rep = 0; rep < 3000; ++rep) {
        const size_t n = 1 + rng() % 7;
        const bool bipartite = (rep % 2 == 0);
        vector<CopyFlowEdge> e;
        WalkCosts c;
        for (size_t i = 0; i < n; ++i) {
            c.copies.push_back((int)(rng() % 4));
            c.first.push_back((double)(int(rng() % 41) - 28));
            c.end.push_back((double)(rng() % 9));
            c.end.push_back((double)(rng() % 9));
            for (size_t j = 0; j < i; ++j)
                if ((rng() % 3) == 0) {
                    const int a = (int)(2 * i + (bipartite ? 0 : rng() & 1));
                    const int b = (int)(2 * j + (bipartite ? 0 : rng() & 1));
                    e.push_back({a, b, 0, 0, (uint64_t)e.size()});
                    c.edge.push_back((double)(rng() % 21));
                }
        }
        auto solver = WalkSolver((int)n, e);
        auto result = solver.solve(c, 1);
        vector<int> left, after;
        double actual = 0;
        for (size_t i = 0; i < n; ++i) {
            int x = result.copies[i], y = std::max(1, c.copies[i]);
            CARINA_PHASE_CHECK(x >= 0 && std::max(1, x) == y);
            after.push_back(x);
            after.push_back(x);
            left.push_back(y);
            left.push_back(y);
            if (x == 1) actual += c.first[i];
        }
        for (size_t i = 0; i < e.size(); ++i) {
            const int x = result.flow[i];
            actual += x * c.edge[i];
            CARINA_PHASE_CHECK(x >= 0);
            after[e[i].a] -= x;
            after[e[i].b ^ 1] -= x;
        }
        for (size_t i = 0; i < after.size(); ++i) {
            CARINA_PHASE_CHECK(after[i] >= 0);
            actual += after[i] * c.end[i];
        }
        CARINA_PHASE_CHECK(std::accumulate(after.begin(), after.end(), int64_t(0)) == result.n_ends);
        if (!bipartite) continue;
        double best = std::numeric_limits<double>::infinity();
        auto visit = [&](auto&& self, size_t k, double price) -> void {
            if (k == e.size()) {
                for (size_t i = 0; i < n; ++i) {
                    double open = left[2 * i] * c.end[2 * i] + left[2 * i + 1] * c.end[2 * i + 1];
                    if (c.copies[i] <= 1) {
                        open += c.first[i];
                        if (left[2 * i] && left[2 * i + 1]) open = std::min(0.0, open);
                    }
                    price += open;
                }
                best = std::min(best, price);
                return;
            }
            const int a = e[k].a, b = e[k].b ^ 1, max = std::min(left[a], left[b]);
            for (int j = 0; j <= max; ++j) {
                left[a] -= j;
                left[b] -= j;
                self(self, k + 1, price + j * c.edge[k]);
                left[a] += j;
                left[b] += j;
            }
        };
        visit(visit, 0, 0.0);
        CARINA_PHASE_CHECK(actual == best);
    }
}
} // namespace
static int run() {
    std::mt19937_64 rng(1);
    forests(rng);
    ends();
    covers(rng);
    std::cerr << "exact forest=3000 orientations=16 conditional covers=3000\n";
    return 0;
}
} // namespace signed_fit

namespace molecule_support {
namespace {
using Store = carina_ext::PackedReadStore;
using Strings = std::vector<std::string>;
using Counts = std::map<std::string, int64_t>;

void require(bool result) {
    if (!result) throw std::runtime_error("inconsistent molecule support");
}

Counts words(const std::string& sequence) {
    Counts counts;
    for (size_t i = 0; i + 31 <= sequence.size(); ++i) {
        const auto key = sequence.substr(i, 31);
        ++counts[std::min(key, carina::revcomp(key))];
    }
    return counts;
}

std::vector<int64_t> reference(const Strings& raw, const Strings& consensus) {
    Counts molecules;
    for (const auto& read : raw)
        for (const auto& item : words(read)) ++molecules[item.first];
    std::vector<int64_t> result(raw.size());
    for (size_t i = 0; i < raw.size(); ++i) {
        auto input = words(raw[i]);
        for (const auto& [key, count] : input)
            if (molecules.at(key) == 1) result[i] -= count;
        for (const auto& [key, count] : words(consensus[i]))
            if (molecules[key] == (int64_t)input.count(key)) result[i] += count;
    }
    return result;
}

void check(const Strings& raw, const Strings& consensus, const std::vector<int64_t>& expected) {
    const char* tmp = std::getenv("CARINA_TEST_TMP");
    const std::string dir = std::string(tmp && *tmp ? tmp : ".") + "/molecule." + std::to_string(getpid());
    Store a, b;
    require(a.open_for_write(dir + ".a"));
    require(b.open_for_write(dir + ".b"));
    for (size_t i = 0; i < raw.size(); ++i) {
        a.append_seq(raw[i], 35, i % 2, i % 3 == 0, {i, i + 1}, i % 3);
        b.append_seq(consensus[i], 35, i % 2, i % 3 == 0, {i, i + 1}, i % 3);
    }
    require(a.finalize_and_mmap(false) && b.finalize_and_mmap(false));
    using carina::v10::read_choice::differences;
    require(differences(a, b, 1) == expected);
    require(differences(a, b, 4, 1) == expected);
    require(carina::v10::select_reads(a, b, dir + ".chosen", 4));
    for (size_t i = 0; i < raw.size(); ++i) {
        std::string observed;
        b.decode_seq(i, observed);
        require(observed == (expected[i] > 0 ? raw[i] : consensus[i]));
        require(a.meta[i].h == b.meta[i].h && a.meta[i].flags == b.meta[i].flags);
        require(a.meta[i].regime == b.meta[i].regime && a.meta[i].trio_hap == b.meta[i].trio_hap);
    }
}
} // namespace

static int run() {
    check({}, {}, {});
    Strings raw = {std::string(512, 'A'), std::string(43, 'T'), std::string(65, 'C'), "T", ""};
    Strings revised = {std::string(55, 'C'), std::string(50, 'A'), std::string(66, 'G'), "A", ""};
    std::mt19937_64 gen(1997);
    std::string text;
    for (int i = 0; i < 5000; ++i) text += "ACGT"[gen() % 4];
    for (size_t j = 0; j < 640; ++j) {
        const std::string word = text.substr(gen() % 4400, 1 + gen() % 520);
        raw.push_back(word);
        revised.push_back(word);
        auto& s = (j % 2 ? raw : revised).back();
        if (j % 3 != 0) s[gen() % s.size()] = "ACGT"[gen() % 4];
        if (j % 5 == 0) s += word;
    }
    const auto truth = reference(raw, revised);
    require(truth[0] == 0 && truth[2] == 1);
    require(*std::min_element(truth.begin(), truth.end()) < 0);
    check(raw, revised, truth);
    check(raw, raw, std::vector<int64_t>(raw.size(), 0));
    std::vector<size_t> order(raw.size());
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), gen);
    Strings a, b;
    std::vector<int64_t> answer;
    for (size_t i : order) {
        a.push_back(carina::revcomp(raw[i]));
        b.push_back(carina::revcomp(revised[i]));
        answer.push_back(truth[i]);
    }
    check(a, b, answer);
    std::cerr << "Molecule comparison: " << raw.size() << " paired reads, both strands, direct reference passed\n";
    // Regression: DeltaPage::split must skip 'N'/'n' identically to words() so key counts never diverge.
    {
        std::string s_n = text.substr(0, 60) + "N" + text.substr(60, 60) + "n" + text.substr(120, 60);
        size_t w_cnt = 0, sp_cnt = 0;
        carina::v10::read_choice::words(s_n, [&](uint64_t) { ++w_cnt; });
        carina::v10::read_choice::DeltaPage::split(s_n, 1, [&](std::string_view piece, size_t n, int) {
            require(piece.find_first_of("Nn") == std::string_view::npos);
            sp_cnt += n;
        });
        require(w_cnt == sp_cnt && w_cnt == 90);
    }
    return 0;
}
} // namespace molecule_support

namespace word_strands {
// The independent spelling oracle below counts all occurrences, including
// ineligible copies; no production rolling state or bucketing is reused.

namespace hd = carina::v10::hook_detail;
using Index = hd::HicKmerIndex;
using Table = std::map<uint64_t, std::vector<std::pair<uint32_t, bool>>>;
using Counts = std::map<uint64_t, uint64_t>;

static void require(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}

static std::string bases(size_t n) {
    static std::mt19937 rng(91311);
    std::string s;
    for (size_t i = 0; i < n; ++i) s += "ACGT"[rng() % 4];
    return s;
}

static Table spell(const std::vector<Index::Source>& sources) {
    Table words;
    for (size_t i = 0; i < sources.size(); ++i) {
        const auto& s = *sources[i].seq;
        for (size_t j = 0; j + 31 <= s.size(); ++j) {
            uint64_t f = 0, r = 0;
            size_t k = 0;
            for (; k < 31; ++k) {
                const size_t b = std::string_view("ACGT").find(s[j + k]);
                if (b == std::string_view::npos) break;
                f = 4 * f + b;
                r |= uint64_t(3 - b) << (2 * k);
            }
            if (k == 31) {
                auto x = carina_ext::TrioYakFilter::yak_hash64(std::min(f, r), (uint64_t{1} << 62) - 1);
                words[x].emplace_back(static_cast<uint32_t>(i), f > r);
            }
        }
    }
    return words;
}

static void check(const Index& idx, const std::vector<Index::Source>& sources, const Index::PairTables& counts,
                  const Table& book) {
    size_t n = 0, retained = 0;
    for (const auto& b : idx.buckets) n += b.codes.size();
    Counts want, got;
    for (const auto& [x, ids] : book) {
        bool eligible = ids.size() == 1 && sources[ids.front().first].eligible;
        uint32_t owner = 0;
        require(idx.find(x, owner) == eligible, "wrong singleton support");
        if (eligible) {
            require(ids[0].first == owner, "wrong full owner");
            ++retained;
        }
        if (ids.size() == 2 && ids[0].first != ids[1].first) {
            auto u = ids[0].first, v = ids[1].first;
            if (ids[0].second != ids[1].second) std::swap(u, v);
            ++want[(uint64_t(u) << 32) | v];
        }
    }
    for (const auto& part : counts) {
        require(std::is_sorted(part.begin(), part.end()), "unordered owner pairs");
        for (const auto& [k, m] : part) got[k] += m;
    }
    require(retained && retained == n, "extra key");
    require(!want.empty() && want == got, "wrong doubleton counts");
}

static void boundary(size_t n) {
    std::string common = bases(160), twice = bases(64), triple = bases(47);
    std::string a = common + "N" + twice + "N" + twice + "N" + triple + "N" + bases(31);
    std::string b = carina::revcomp(common) + "N" + triple + "N" + bases(30);
    std::string c = bases(179) + "N" + triple;
    std::string d = bases(200);
    std::string empty;
    std::vector<Index::Source> src(n, {&empty, false});
    src[0] = {&a, true};
    src[1] = {&b, false};
    src[n - 1] = {&c, true};
    src[n - 2] = {&d, false};
    if (n > Index::OWNER_MASK + 1u) {
        // IDs 0 and 2^18 share the same low bits. They must not be combined.
        require(n - 1 == Index::OWNER_MASK + 1u, "invalid boundary");
        c += "N" + bases(51);
        a += "N" + c.substr(c.size() - 51);
    }
    const auto ref = spell(src);
    Index idx;
    Index::PairTables counts;
    idx.index<true>(src, 4, &counts);
    check(idx, src, counts, ref);
    std::vector<int32_t> hits;
    require(idx.map_read(c, hits) == int32_t(n - 1), "wrong high owner vote");
    auto expected = hits;
    require(idx.map_read(carina::revcomp(c), hits) == int32_t(n - 1) && hits == expected, "wrong reverse vote");
    require(idx.map_read(d, hits) == -1 && hits.empty(), "ineligible votes");
    std::vector<Index::Chunk> parts;
    for (uint32_t u : {uint32_t(n - 1), 0u, uint32_t(n - 2), 1u}) {
        const size_t stop = src[u].seq->size() - 30;
        for (size_t i = 0; i < stop; i += 7) {
            parts.push_back({u, i, std::min(i + 7, stop) + 30});
        }
    }
    for (int nt : {1, 4}) {
        Index fresh;
        fresh.buckets.resize(hd::HIC_NUM_BKTS);
        counts.assign(hd::HIC_NUM_SHARDS, {});
        Index::fill_pass<true, true>(fresh, src, parts, nt, &counts, hd::HIC_SHARDS_PER_PASS);
        check(fresh, src, counts, ref);
    }
}

static int run() {
    boundary(4);
    boundary((Index::OWNER_MASK >> 1) + 1u);
    boundary((Index::OWNER_MASK >> 1) + 2u);
    boundary(Index::OWNER_MASK + 1u);
    boundary(Index::OWNER_MASK + 2u);
    carina::v10::UnitigGraphView v;
    Index idx;
    std::vector<int32_t> hits{1};
    require(idx.build(v, 4) && idx.map_read(bases(64), hits) < 0 && hits.empty(), "empty graph");
    v.unitigs.resize(2);
    require(!idx.build(v, 4), "duplicate ID");
    for (int32_t bad : {-1, 2}) {
        v.unitigs[1].id = bad;
        require(!idx.build(v, 4), "invalid ID");
    }
    std::swap(v.unitigs[0], v.unitigs[1]);
    v.unitigs[0].id = 1;
    v.unitigs[0].seq = bases(31);
    v.unitigs[1].seq = std::string(5, 'N') + v.unitigs[0].seq;
    v.unitigs[1].copy_class = carina::v10::CopyClass::TWO_N;
    require(idx.build(v, 4) && idx.map_read(v.unitigs[0].seq, hits) < 0, "hidden copy");
    v.unitigs[1].seq.clear();
    require(idx.build(v, 4) && idx.map_read(v.unitigs[0].seq, hits) == 1, "unique vote");
    require(idx.map_read(v.unitigs[0].seq.substr(0, 30), hits) == -1 && hits.empty(), "short read");
    std::cout << "Verified full owners and doubletons\n";
    return 0;
}
} // namespace word_strands

namespace simple_paths {
// Compare every possible exit against enumeration with an explicit visited
// mask. Do not reuse the production alternating-forest traversal.

using namespace carina::v10;
using std::size_t;
using std::vector;

static void check(const origin::Terminals& ends, const std::vector<size_t>& turn) {
    const size_t n = turn.size();
    origin::ExitPaths walk(n);
    std::map<size_t, size_t> left;
    for (size_t i = 0; i < n; ++i) left[i] = 2 * i + turn[i];
    vector<vector<size_t>> next(2 * n);
    origin::Weights span;
    for (const auto& [ends2, w] : ends.span) {
        const auto a = ends2.first, b = ends2.second;
        walk.connect(a, b);
        next[a].push_back(b ^ 1);
        next[b].push_back(a ^ 1);
        auto& z = span[{a / 2, b / 2}];
        z = std::max(z, w);
    }
    vector<vector<uint8_t>> ok(2 * n, vector<uint8_t>(2 * n));
    vector<unsigned> visit((size_t{1} << n) * (2 * n));
    for (size_t s = 0; s < 2 * n; ++s) {
        auto expand = [&](auto&& self, size_t x, size_t seen) -> void {
            ok[s][x] = 1;
            auto& v = visit[(2 * n) * seen + x];
            if (v == s + 1) return;
            v = s + 1;
            for (size_t y : next[x]) {
                const size_t bit = size_t{1} << (y / 2);
                if (!(seen & bit)) self(self, y, seen | bit);
            }
        };
        expand(expand, s, size_t{1} << (s / 2));
        walk.from(s);
        for (size_t t = 0; t < 2 * n; ++t) CARINA_PHASE_CHECK(walk.reaches(t) == ok[s][t]);
    }
    origin::StrandCounts counts;
    origin::Weights expect;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j) {
            const origin::Pair k{i, j};
            counts[k] = {3, 7};
            expect[k] = span[k];
            for (size_t d = 0; d != 2; ++d) {
                size_t a = left[i], b = left[j] ^ d;
                const bool direct = ok[a][b] || ok[a ^ 1][b ^ 1];
                CARINA_PHASE_CHECK(direct == (ok[b][a] || ok[b ^ 1][a ^ 1]));
                expect[k] += direct ? counts[k][d] : -counts[k][d];
            }
        }
    CARINA_PHASE_CHECK(origin::sequence_links(n, ends, left, counts) == expect);
}

static int run() {
    std::mt19937_64 rng(33198);
    size_t tests = 0;
    for (size_t n = 2; n <= 10; ++n) {
        vector<origin::Pair> pairs;
        for (size_t u = 0; u < 2 * n; ++u)
            for (size_t v = u + 1; v < 2 * n; ++v) {
                if (u / 2 != v / 2) pairs.emplace_back(u, v);
            }
        size_t cases = n <= 3 ? (size_t{1} << pairs.size()) : 128;
        for (size_t m = 0; m < cases; ++m) {
            origin::Terminals g;
            const unsigned density = rng() % 100;
            for (size_t i = 0; i < pairs.size(); ++i) {
                const bool keep = n <= 3 ? ((m >> i) & 1) : rng() % 100 < density;
                if (keep) g.span[pairs[i]] = 1 + rng() % 17;
            }
            vector<size_t> turn(n);
            for (auto& x : turn) x = rng() & 1;
            check(g, turn);
            tests += 2 * n;
        }
    }
    std::cout << "Verified " << tests << " starting ports and strand counts\n";
    return 0;
}
} // namespace simple_paths

static bool check_all() {
    bool ok = true;
    ok &= forced::run() == 0;
    ok &= chain::run() == 0;
    ok &= spur::run() == 0;
    ok &= symmetric::run() == 0;
    ok &= internal_choices::run() == 0;
    ok &= independent_blocks::run() == 0;
    ok &= direction::run() == 0;
    ok &= arm_tables::run() == 0;
    ok &= signed_fit::run() == 0;
    ok &= molecule_support::run() == 0;
    ok &= word_strands::run() == 0;
    ok &= simple_paths::run() == 0;
    return ok;
}
} // namespace phase_contract

#undef CARINA_PHASE_CHECK
