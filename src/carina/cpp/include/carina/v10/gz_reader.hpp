#pragma once
// Reads a gzip file with many threads
//
// A gzip file is one long chain: every piece refers back to the 32 KB before it, and where a piece begins is written nowhere. So it is usually unpacked by one
// thread. But where a block of it begins can be found: its header holds codes that must be complete, which hardly any other place is by chance. So the file is
// cut into parts; each is unpacked from the first block found in it, with marks wherever it refers to what came before it and is not known yet. Once the part
// before it is there, the marks are filled in. A part ends exactly where the next one begins, or the next one began at a wrong place and is unpacked again by
// the one before. And every file states the sum (CRC32) and the length of what it holds: these have to be right. Files that are not packed are passed on.

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

namespace carina::v10 {
namespace gz {

constexpr size_t kWindow = 32768; // how far back a reference reaches

// The bytes of a file. Each has its address from the beginning, but they come only when they are needed, and go when they are not any more. They are read one
// after another, whoever asks: that is what any file system does best. To map the file would be slow where it lies on another computer.
class Bytes {
public:
    Bytes() = default;
    Bytes(const Bytes&) = delete;
    Bytes& operator=(const Bytes&) = delete;
    ~Bytes() { close(); }
    bool open(const std::string& path) {
        close();
        file_ = ::open(path.c_str(), O_RDONLY);
        struct stat st{};
        if (file_ < 0 || ::fstat(file_, &st) != 0 || !S_ISREG(st.st_mode)) return false;
        size_ = (size_t)st.st_size;
        if (size_ == 0) return true;
        void* const p = ::mmap(nullptr, size_, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0); // addresses only
        if (p == MAP_FAILED) { size_ = 0; return false; }
        data_ = static_cast<uint8_t*>(p);
        return true;
    }
    void close() {
        if (data_) ::munmap(data_, size_);
        if (file_ >= 0) ::close(file_);
        data_ = nullptr;
        file_ = -1;
        size_ = there_ = gone_ = 0;
        broken_ = false;
    }
    size_t size() const { return size_; }
    const uint8_t* data() const { return data_; }
    // From now on all up to `to` are there, or all to the end. Returns up to where.
    size_t reach(size_t to) {
        const size_t n = there_.load(std::memory_order_acquire);
        return n >= std::min(to, size_) ? n : read(to);
    }
    // None before `to` is needed any more.
    void let_go(size_t to) {
        const size_t n = to / kAtOnce * kAtOnce;
        if (n <= gone_) return;
        ::madvise(data_ + gone_, n - gone_, MADV_DONTNEED);
        ::mprotect(data_ + gone_, n - gone_, PROT_NONE);
        gone_ = n;
    }
    bool broken() const { return broken_; }

private:
    static constexpr size_t kAtOnce = (size_t)1 << 20;
    size_t read(size_t to) {
        const std::lock_guard<std::mutex> lock(mutex_);
        size_t n = there_;
        while (n < std::min(to, size_)) {
            const size_t most = std::min(kAtOnce, size_ - n);
            size_t got = 0;
            if (::mprotect(data_ + n, most, PROT_READ | PROT_WRITE) != 0) broken_ = true;
            while (got < most && !broken_) {
                const ssize_t k = ::pread(file_, data_ + n + got, most - got, (off_t)(n + got));
                if (k > 0) got += (size_t)k;
                else if (k == 0 || errno != EINTR) broken_ = true; // it is shorter than it was, or cannot be read
            }
            n += most; // what is missing is zero
            there_.store(n, std::memory_order_release);
        }
        return n;
    }
    int file_ = -1;
    uint8_t* data_ = nullptr;
    size_t size_ = 0, gone_ = 0;
    std::atomic<size_t> there_{0};
    std::atomic<bool> broken_{false};
    std::mutex mutex_;
};

// The next bits of the file. Behind its end there are zeros; `over()` tells whether any of them has been used.
class Bits {
public:
    Bits(Bytes& file, uint64_t at) : file_(file), data_(file.data()), size_(file.size()) { seek(at); }
    void seek(uint64_t bit) { next_ = (size_t)(bit / 8); held_ = 0; n_ = 0; fill(); drop((int)(bit % 8)); }
    uint64_t at() const { return (uint64_t)next_ * 8 - (uint64_t)n_; }
    void fill() { // 56 bits or more
        if (next_ + 8 > there_) there_ = file_.reach(next_ + 8);
        if (next_ + 8 <= there_) {
            uint64_t x;
            std::memcpy(&x, data_ + next_, 8);
            held_ |= x << n_;
            const int bytes = (63 - n_) / 8;
            next_ += (size_t)bytes;
            n_ += 8 * bytes;
            if (n_ < 64) held_ &= (1ULL << n_) - 1;
        } else {
            for (; n_ <= 56; n_ += 8, ++next_) held_ |= (uint64_t)(next_ < size_ ? data_[next_] : 0u) << n_;
        }
    }
    uint64_t peek() const { return held_; }
    void drop(int n) { held_ >>= n; n_ -= n; }
    uint32_t take(int n) { const auto x = (uint32_t)(held_ & ((1ULL << n) - 1)); drop(n); return x; }
    bool over() const { return at() > (uint64_t)size_ * 8; }

private:
    Bytes& file_;
    const uint8_t* data_;
    size_t size_, there_ = 0, next_ = 0;
    uint64_t held_ = 0;
    int n_ = 0;
};

// A prefix code. An entry holds the symbol and the number of its bits; codes longer than kFast bits lead to a second table.
template <int kFast>
class Code {
public:
    // False if the code has too many words or is incomplete, unless it has but one word of one bit or `none` is allowed to have none.
    bool set(const uint8_t* bits, int n, bool none) {
        std::array<int, 16> count{};
        for (int s = 0; s < n; ++s) ++count[bits[s]];
        if (count[0] == n) { std::fill(table_.begin(), table_.end(), 0u); return none; }
        int left = 1;
        for (int b = 1; b < 16; ++b) { left = 2 * left - count[(size_t)b]; if (left < 0) return false; }
        if (left > 0 && !(none && count[0] == n - 1 && count[1] == 1)) return false;
        std::array<uint32_t, 16> next{};
        for (int b = 1; b < 15; ++b) next[(size_t)b + 1] = (next[(size_t)b] + (uint32_t)count[(size_t)b]) << 1;
        table_.assign((size_t)1 << kFast, 0u);
        for (int s = 0; s < n; ++s) {
            const int b = bits[s];
            if (b == 0) continue;
            uint32_t word = next[(size_t)b]++, turned = 0;
            for (int i = 0; i < b; ++i) turned |= (word >> i & 1u) << (b - 1 - i);
            const uint32_t entry = (uint32_t)s << 8 | (uint32_t)b;
            if (b <= kFast) {
                for (size_t k = turned; k < (size_t)1 << kFast; k += (size_t)1 << b) table_[k] = entry;
            } else {
                uint32_t& to = table_[turned & ((1u << kFast) - 1)];
                if (to == 0) { to = (uint32_t)table_.size() << 8 | kLong; table_.resize(table_.size() + ((size_t)1 << (15 - kFast)), 0u); }
                const size_t from = table_[turned & ((1u << kFast) - 1)] >> 8;
                for (size_t k = turned >> kFast; k < (size_t)1 << (15 - kFast); k += (size_t)1 << (b - kFast)) table_[from + k] = entry;
            }
        }
        return true;
    }
    // The next symbol, or -1. Needs 15 bits.
    int next(Bits& in) const {
        uint32_t e = table_[(size_t)(in.peek() & ((1u << kFast) - 1))];
        if ((e & 0xFFu) == kLong) e = table_[(size_t)(e >> 8) + (size_t)(in.peek() >> kFast & ((1u << (15 - kFast)) - 1))];
        const int b = (int)(e & 0xFFu);
        if (b == 0) return -1;
        in.drop(b);
        return (int)(e >> 8);
    }

private:
    static constexpr uint32_t kLong = 0xFF;
    std::vector<uint32_t> table_ = std::vector<uint32_t>((size_t)1 << kFast, 0u);
};

struct Codes {
    Code<11> words;
    Code<9> distances;
    // Reads the codes that a block begins with. False if they cannot be codes.
    bool read(Bits& in) {
        in.fill();
        const int n = (int)in.take(5) + 257, d = (int)in.take(5) + 1, c = (int)in.take(4) + 4;
        if (n > 286 || d > 30) return false;
        static constexpr std::array<uint8_t, 19> kOrder{16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
        std::array<uint8_t, 19> of{};
        in.fill();
        int left = 128;
        for (int i = 0; i < c; ++i) {
            if (i == 14) in.fill();
            const auto b = (uint8_t)in.take(3);
            of[kOrder[(size_t)i]] = b;
            if (b > 0) left -= 128 >> b;
        }
        if (left != 0 || !lengths_.set(of.data(), 19, false)) return false;
        std::array<uint8_t, 316> bits{};
        for (int i = 0; i < n + d; ) {
            in.fill();
            const int s = lengths_.next(in);
            if (s < 0) return false;
            if (s < 16) { bits[(size_t)i++] = (uint8_t)s; continue; }
            if (s == 16 && i == 0) return false;
            const uint8_t what = s == 16 ? bits[(size_t)i - 1] : (uint8_t)0;
            const int times = s == 16 ? 3 + (int)in.take(2) : s == 17 ? 3 + (int)in.take(3) : 11 + (int)in.take(7);
            if (i + times > n + d) return false;
            std::fill_n(bits.begin() + i, times, what);
            i += times;
        }
        return bits[256] != 0 && !in.over() && words.set(bits.data(), n, false) && distances.set(bits.data() + n, d, true);
    }
    void fixed() {
        std::array<uint8_t, 288> bits;
        for (int s = 0; s < 288; ++s) bits[(size_t)s] = s < 144 ? 8 : s < 256 ? 9 : s < 280 ? 7 : 8;
        words.set(bits.data(), 288, false);
        std::array<uint8_t, 32> five;
        five.fill(5);
        distances.set(five.data(), 32, false);
    }

private:
    Code<7> lengths_;
};

// What a part holds: 16 bits for every byte, a byte or 256 + its place in the 32 KB before the part.
struct End { size_t at; uint32_t crc, length; }; // a file within the file ends here, with what it states
struct Part {
    std::vector<uint16_t> words = std::vector<uint16_t>(kWindow); // the first ones are the marks
    size_t n = kWindow;
    std::vector<End> ends;
    std::vector<uint8_t> bytes;
    std::vector<uint32_t> sums; // of the stretches between the ends
    bool good = true;
    uint64_t next = 0; // bit at which the following part begins

    void begin() {
        for (size_t i = 0; i < kWindow; ++i) words[i] = (uint16_t)(256 + i);
        n = kWindow;
        ends.clear();
        good = true;
    }
    uint16_t* room(size_t more) {
        if (n + more > words.size()) words.resize(std::max(n + more, words.size() * 2));
        return words.data();
    }
};

// Unpacks one block of which three bits have been read. False if it is none.
static inline bool unpack_block(Bits& in, uint32_t kind, Bytes& file, Codes& codes, Part& out) {
    static constexpr std::array<uint16_t, 29> kLength{3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
    static constexpr std::array<uint8_t, 29> kLengthBits{0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
    static constexpr std::array<uint16_t, 30> kDistance{1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
    static constexpr std::array<uint8_t, 30> kDistanceBits{0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};
    if (kind == 0) { // as it is
        const auto at = (size_t)((in.at() + 7) / 8);
        const uint8_t* const data = file.data();
        if (file.reach(at + 4) < at + 4) return false;
        const size_t n = data[at] | (size_t)data[at + 1] << 8;
        if ((n ^ (data[at + 2] | (size_t)data[at + 3] << 8)) != 0xFFFF || file.reach(at + 4 + n) < at + 4 + n) return false;
        uint16_t* const w = out.room(n);
        for (size_t i = 0; i < n; ++i) w[out.n + i] = data[at + 4 + i];
        out.n += n;
        in.seek((uint64_t)(at + 4 + n) * 8);
        return true;
    }
    if (kind == 1) codes.fixed();
    else if (kind != 2 || !codes.read(in)) return false;
    constexpr size_t kAtOnce = 1 << 16;
    for (;;) {
        uint16_t* const w = out.room(kAtOnce + 258 + 8);
        size_t n = out.n;
        for (const size_t stop = n + kAtOnce; n < stop; ) {
            in.fill();
            int s = codes.words.next(in);
            if (s < 256) { // up to three in a row
                if (s < 0) return false;
                w[n++] = (uint16_t)s;
                s = codes.words.next(in);
                if (s < 256) {
                    if (s < 0) return false;
                    w[n++] = (uint16_t)s;
                    s = codes.words.next(in);
                    if (s < 256) {
                        if (s < 0) return false;
                        w[n++] = (uint16_t)s;
                        continue;
                    }
                }
                if (s != 256) in.fill();
            }
            if (s == 256) { out.n = n; return !in.over(); }
            if ((s -= 257) >= 29) return false;
            const size_t length = kLength[(size_t)s] + in.take(kLengthBits[(size_t)s]);
            in.fill();
            const int d = codes.distances.next(in);
            if (d < 0 || d >= 30) return false;
            const size_t back = kDistance[(size_t)d] + in.take(kDistanceBits[(size_t)d]);
            if (back > n) return false;
            const uint16_t* from = w + n - back;
            uint16_t* to = w + n;
            n += length;
            if (back >= 8) for (size_t i = 0; i < length; i += 8) std::memcpy(to + i, from + i, 16);
            else for (size_t i = 0; i < length; ++i) to[i] = from[i];
        }
        out.n = n;
        if (in.over()) return false;
    }
}

// The length of a gzip header at `at`, or 0.
static inline size_t header(Bytes& file, size_t at) {
    const uint8_t* const data = file.data();
    size_t there = file.reach(at + 18);
    if (there < at + 18 || data[at] != 0x1F || data[at + 1] != 0x8B || data[at + 2] != 8 || (data[at + 3] & 0xE0) != 0) return 0;
    const uint8_t flags = data[at + 3];
    size_t p = at + 10;
    auto is_there = [&] { return p < there || (there = file.reach(p + 1)) > p; };
    if (flags & 4) p += 2 + (data[p] | (size_t)data[p + 1] << 8);
    for (const uint8_t f : {8, 16}) if (flags & f) { while (is_there() && data[p] != 0) ++p; ++p; }
    if (flags & 2) p += 2;
    return is_there() ? p - at : 0;
}

} // namespace gz

class GzReader {
public:
    GzReader() = default;
    GzReader(const GzReader&) = delete;
    GzReader& operator=(const GzReader&) = delete;
    ~GzReader() { close(); }

    bool open(const std::string& path, int n_threads, size_t part_bytes = (size_t)1 << 20) {
        close();
        if (!file_.open(path)) return close(), false;
        size_ = file_.size();
        if (size_ == 0 && path.size() >= 3 && path[path.size() - 3] == '.' &&
            (path[path.size() - 2] == 'g' || path[path.size() - 2] == 'G') &&
            (path[path.size() - 1] == 'z' || path[path.size() - 1] == 'Z')) {
            return close(), false;
        }
        packed_ = file_.reach(2) >= 2 && file_.data()[0] == 0x1F && file_.data()[1] == 0x8B;
        part_bytes_ = std::max<size_t>(256, part_bytes);
        n_parts_ = (size_ + part_bytes_ - 1) / part_bytes_;
        starts_ = std::make_unique<Start[]>(n_parts_ + 1);
        const int nt = std::clamp(n_threads, 1, kThreads);
        for (int k = 0; k < nt + nt / 4 + 2; ++k) slots_.push_back(std::make_unique<Slot>());
        ok_ = true;
        if (size_ > 0) for (int t = 0; t < nt; ++t) threads_.emplace_back([this] { work(); });
        return true;
    }
    // The next bytes, as many as there are at once; none at the end, or where the file is damaged. They stay until the next call.
    std::pair<const char*, size_t> next() {
        std::unique_lock<std::mutex> lock(mutex_);
        while (ok_ && given_ < n_parts_) {
            Slot& s = slot(given_);
            changed_.wait(lock, [&] { return s.state == State::kReady || !ok_; });
            if (!ok_) break;
            file_.let_go(std::min(size_, (given_ + 1) * part_bytes_));
            now_.swap(s.part.bytes);
            s.part.bytes.clear();
            ok_ = !file_.broken() && (!packed_ || adds_up(s.part));
            s.state = State::kFree;
            ++given_;
            changed_.notify_all();
            if (ok_ && !now_.empty()) return {reinterpret_cast<const char*>(now_.data()), now_.size()};
        }
        return {nullptr, 0};
    }
    // Has all been read without a fault?
    bool ok() const { return ok_; }
    void close() {
        { std::lock_guard<std::mutex> lock(mutex_); stop_ = true; }
        changed_.notify_all();
        for (auto& t : threads_) t.join();
        threads_.clear();
        slots_.clear();
        starts_.reset();
        file_.close();
        size_ = n_parts_ = begun_ = chained_ = expected_ = given_ = 0;
        stop_ = ok_ = false;
        sum_ = 0;
        length_ = 0;
    }

private:
    static constexpr uint64_t kNone = std::numeric_limits<uint64_t>::max();
    static constexpr int kThreads = 32; // more than so many unpack faster than one can read what they give
    struct Start { std::once_flag once; uint64_t bit = kNone; std::atomic<bool> wrong{false}; };
    enum class State { kFree, kUnpacking, kUnpacked, kToFill, kFilling, kReady };
    struct Slot { State state = State::kFree; gz::Part part; std::array<uint8_t, gz::kWindow> before; };
    Slot& slot(size_t i) { return *slots_[i % slots_.size()]; }

    // Where does the first block begin that can be found in part i? One with codes of its own that is not the last one of a file, or a file within the file.
    uint64_t start(size_t i, gz::Codes& codes, gz::Part& scratch) {
        Start& s = starts_[i];
        std::call_once(s.once, [&] { s.bit = i == 0 ? 0 : find(i, codes, scratch); });
        return s.bit;
    }
    uint64_t find(size_t i, gz::Codes& codes, gz::Part& scratch) {
        const size_t from = i * part_bytes_, to = std::min(size_, from + part_bytes_);
        const size_t there = file_.reach(to + 8);
        for (size_t byte = from; byte < to; ++byte) {
            const uint64_t bit = (uint64_t)byte * 8;
            if (const size_t h = gz::header(file_, byte); h > 0 && is_block(bit + 8 * (uint64_t)h, codes, scratch)) return bit;
            uint64_t x = 0;
            std::memcpy(&x, file_.data() + byte, std::min<size_t>(8, there - byte));
            for (uint64_t b = 0; b < 8; ++b, x >>= 1) if ((x & 7u) == 4u && (x >> 3 & 31u) < 30u && (x >> 8 & 31u) < 30u && is_block(bit + b, codes, scratch)) return bit + b;
        }
        return kNone;
    }
    bool is_block(uint64_t bit, gz::Codes& codes, gz::Part& scratch) { // and is what follows one?
        gz::Bits in(file_, bit);
        scratch.n = gz::kWindow;
        const uint32_t first = in.take(3);
        if (!gz::unpack_block(in, first >> 1, file_, codes, scratch)) return false;
        in.fill();
        return (first & 1u) != 0u || in.take(3) >> 1 != 3u;
    }
    // Unpacks part i, up to where a later one begins.
    void unpack(size_t i, gz::Part& out, gz::Codes& codes, gz::Part& scratch) {
        out.begin();
        out.next = n_parts_;
        out.good = false;
        uint64_t bit = start(i, codes, scratch);
        if (bit == kNone) return;
        size_t follows = i + 1;
        gz::Bits in(file_, bit);
        bool file_begins = bit % 8 == 0 && gz::header(file_, (size_t)(bit / 8)) > 0;
        for (;; bit = in.at()) {
            for (; follows < n_parts_ && bit >= (uint64_t)(follows * part_bytes_) * 8; ++follows) {
                const uint64_t there = start(follows, codes, scratch);
                if (there != kNone && there > bit) break;
                if (there == bit) { out.next = follows; out.good = true; return; }
                starts_[follows].wrong = true;
            }
            if (stop_ || starts_[i].wrong) return;
            if (file_begins) {
                const auto at = (size_t)(bit / 8);
                if (const size_t h = gz::header(file_, at); h > 0) in.seek(bit + 8 * (uint64_t)h);
                else { // the last file may be followed by zeros
                    out.good = true;
                    for (size_t p = at, there = 0; p < size_ && out.good; ++p) {
                        if (p >= there) there = file_.reach(p + 1);
                        out.good = file_.data()[p] == 0;
                    }
                    return;
                }
                file_begins = false;
            }
            in.fill();
            const uint32_t first = in.take(3);
            if (!gz::unpack_block(in, first >> 1, file_, codes, out)) return;
            if (first & 1u) { // it was the last one of a file
                const auto at = (size_t)((in.at() + 7) / 8);
                if (file_.reach(at + 8) < at + 8) return;
                gz::End e{out.n, 0, 0};
                std::memcpy(&e.crc, file_.data() + at, 4);
                std::memcpy(&e.length, file_.data() + at + 4, 4);
                out.ends.push_back(e);
                in.seek((uint64_t)(at + 8) * 8);
                file_begins = true;
            }
        }
    }
    static void fill(gz::Part& p, const std::array<uint8_t, gz::kWindow>& before) {
        const size_t n = p.n - gz::kWindow;
        const uint16_t* const w = p.words.data() + gz::kWindow;
        p.bytes.resize(n);
        for (size_t i = 0; i < n; i += 32) { // mostly there is nothing to fill in
            const size_t to = std::min(n, i + 32);
            uint16_t any = 0;
            for (size_t k = i; k < to; ++k) any |= w[k];
            if (any < 256) for (size_t k = i; k < to; ++k) p.bytes[k] = (uint8_t)w[k];
            else for (size_t k = i; k < to; ++k) p.bytes[k] = w[k] < 256 ? (uint8_t)w[k] : before[w[k] - 256u];
        }
        p.sums.clear();
        for (size_t e = 0, from = 0; e <= p.ends.size(); ++e) {
            const size_t to = e < p.ends.size() ? p.ends[e].at - gz::kWindow : n;
            p.sums.push_back((uint32_t)::crc32_z(0, p.bytes.data() + from, to - from));
            from = to;
        }
    }
    // Parts that are unpacked learn what was before them, one after another. Their marks are then filled in side by side.
    void chain() {
        for (; chained_ < begun_ && slot(chained_).state == State::kUnpacked; ++chained_) {
            Slot& s = slot(chained_);
            if (chained_ != expected_) { s.part.n = gz::kWindow; s.part.ends.clear(); s.part.sums.clear(); s.state = State::kReady; continue; } // another one holds what it does
            if (!s.part.good) { ok_ = false; return; }
            expected_ = s.part.next;
            s.before = last_;
            const uint16_t* const w = s.part.words.data() + s.part.n - gz::kWindow;
            for (size_t k = 0; k < gz::kWindow; ++k) last_[k] = w[k] < 256 ? (uint8_t)w[k] : s.before[w[k] - 256u];
            s.state = State::kToFill;
        }
    }
    void work() {
        gz::Codes codes;
        gz::Part scratch;
        std::unique_lock<std::mutex> lock(mutex_);
        for (;;) {
            size_t i = given_;
            auto to_fill = [&] { for (i = given_; i < chained_; ++i) if (slot(i).state == State::kToFill) return true; return false; };
            auto to_begin = [&] { i = begun_; return begun_ < n_parts_ && begun_ < given_ + slots_.size(); };
            changed_.wait(lock, [&] { return stop_ || to_fill() || to_begin(); });
            if (stop_) return;
            Slot& s = slot(i);
            const bool filling = s.state == State::kToFill;
            s.state = filling ? State::kFilling : State::kUnpacking;
            begun_ += !filling;
            lock.unlock();
            if (filling) fill(s.part, s.before);
            else if (packed_) unpack(i, s.part, codes, scratch);
            else {
                const size_t to = std::min(size_, (i + 1) * part_bytes_);
                file_.reach(to);
                s.part.bytes.assign(file_.data() + i * part_bytes_, file_.data() + to);
            }
            lock.lock();
            s.state = filling || !packed_ ? State::kReady : State::kUnpacked;
            if (packed_) chain();
            changed_.notify_all();
        }
    }
    // Is it what the file states? At the end of the last part all files have to be complete.
    bool adds_up(const gz::Part& p) {
        size_t from = gz::kWindow;
        for (size_t e = 0; e < p.sums.size(); ++e) {
            const size_t to = e < p.ends.size() ? p.ends[e].at : p.n;
            sum_ = (uint32_t)::crc32_combine(sum_, p.sums[e], (z_off_t)(to - from));
            length_ += to - from;
            from = to;
            if (e == p.ends.size()) break;
            if (sum_ != p.ends[e].crc || (uint32_t)length_ != p.ends[e].length) return false;
            sum_ = 0;
            length_ = 0;
        }
        return given_ + 1 < n_parts_ || length_ == 0;
    }

    gz::Bytes file_;
    size_t size_ = 0, part_bytes_ = 0, n_parts_ = 0;
    bool packed_ = false;
    std::atomic<bool> ok_{false}, stop_{false};
    std::unique_ptr<Start[]> starts_;
    std::vector<std::unique_ptr<Slot>> slots_;
    size_t begun_ = 0, chained_ = 0, expected_ = 0, given_ = 0; // parts: these many have been begun, and so on; expected_ is the next one that holds something
    std::array<uint8_t, gz::kWindow> last_{};                  // what came last in the parts that are chained
    std::vector<std::thread> threads_;
    std::mutex mutex_;
    std::condition_variable changed_;
    std::vector<uint8_t> now_;
    uint32_t sum_ = 0;
    uint64_t length_ = 0;
};

// A file, packed or not, as one stream of bytes or of lines.
class FileStream {
public:
    bool open(const std::string& path, int n_threads) {
        at_ = end_ = nullptr;
        return in_.open(path, n_threads);
    }
    bool at_end() { return at_ == end_ && !load(); }
    // Does it go on with this? Asked at the beginning, where there is enough at once.
    bool goes_on_with(std::string_view s) { return !at_end() && (size_t)(end_ - at_) >= s.size() && std::memcmp(at_, s.data(), s.size()) == 0; }
    // The next line without its end. False if there is none.
    bool line(std::string& to) {
        to.clear();
        if (at_end()) return false;
        do {
            const char* const stop = static_cast<const char*>(std::memchr(at_, '\n', (size_t)(end_ - at_)));
            to.append(at_, stop ? stop : end_);
            at_ = stop ? stop + 1 : end_;
            if (!stop) continue;
            if (!to.empty() && to.back() == '\r') to.pop_back();
            break;
        } while (!at_end());
        return true;
    }
    // The next n bytes, or, without `to`, over them. False if there are not so many.
    bool read(void* to, uint64_t n) {
        while (n > 0 && !at_end()) {
            const size_t k = (size_t)std::min<uint64_t>(n, (uint64_t)(end_ - at_));
            if (to) {
                std::memcpy(to, at_, k);
                to = static_cast<char*>(to) + k;
            }
            at_ += k;
            n -= k;
        }
        return n == 0;
    }
    // Has all of it been read without a fault?
    bool ok() const { return in_.ok(); }

private:
    bool load() {
        const auto [data, n] = in_.next();
        at_ = data;
        end_ = data + n;
        return n > 0;
    }
    GzReader in_;
    const char* at_ = nullptr;
    const char* end_ = nullptr;
};

} // namespace carina::v10
