#pragma once

#include "carina/carina_ext_store.hpp"

namespace parent_rows {
using Rows = std::vector<std::vector<uint64_t>>;

inline void freeze(Rows& rows, carina_ext::TrioYakFilter& trio) {
    trio.fbuckets.resize(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        auto& v = rows[i];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        trio.fbuckets[i].assign(v);
    }
}

inline Rows unpack(const carina_ext::TrioYakFilter& trio) {
    if (!trio.flat_table_.empty()) {
        Rows out(carina_ext::TrioYakFilter::FAST_BKTS);
        for (const uint64_t e : trio.flat_table_) {
            if (e == 0ULL) continue;
            const uint64_t x = e >> 2;
            const uint64_t hap_bit = (e & 3ULL) - 1ULL;
            out[(size_t)(x & carina_ext::TrioYakFilter::FAST_MASK)].push_back(((x >> carina_ext::TrioYakFilter::FAST_BITS) << 1) | hap_bit);
        }
        for (auto& v : out) std::sort(v.begin(), v.end());
        return out;
    }
    Rows out;
    for (const auto& b : trio.fbuckets) out.push_back(b.entries());
    return out;
}
} // namespace parent_rows
