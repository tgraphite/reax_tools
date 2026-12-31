#pragma once

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <string_view>
#include <vector>

#if (defined(__unix__) || defined(__APPLE__)) && !defined(__EMSCRIPTEN__)
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#define REAX_HAS_MMAP 1
#endif

class FastLineReader {
public:
    explicit FastLineReader(const std::string& path, std::size_t buf_size = 1 << 20)
        : fp_(std::fopen(path.c_str(), "rb")), buf_(buf_size) {}

    // Zero-copy in-memory reader over an existing buffer (caller retains ownership).
    FastLineReader(const char* mem_data, std::size_t mem_len)
        : fp_(nullptr), mem_data_(mem_data), len_(mem_len), eof_(true) {}

    ~FastLineReader() {
        if (fp_) std::fclose(fp_);
    }

    FastLineReader(const FastLineReader&) = delete;
    FastLineReader& operator=(const FastLineReader&) = delete;

    bool is_open() const { return fp_ != nullptr || mem_data_ != nullptr; }
    bool eof() const { return eof_ && pos_ >= len_; }

    // Returns a zero-copy view of the next line (without trailing \r or \n).
    // The view is valid until the next call to next_line().
    bool next_line(const char*& out_begin, const char*& out_end) {
        if (mem_data_ != nullptr) {
            if (pos_ >= len_) return false;
            const char* start = mem_data_ + pos_;
            const char* nl = static_cast<const char*>(std::memchr(start, '\n', len_ - pos_));
            if (nl != nullptr) {
                out_begin = start;
                out_end = nl;
                if (out_end > out_begin && *(out_end - 1) == '\r') --out_end;
                pos_ = static_cast<std::size_t>((nl - mem_data_) + 1);
            } else {
                out_begin = start;
                out_end = mem_data_ + len_;
                if (out_end > out_begin && *(out_end - 1) == '\r') --out_end;
                pos_ = len_;
            }
            return true;
        }
        if (!fp_) return false;
        while (true) {
            if (pos_ < len_) {
                const char* start = buf_.data() + pos_;
                const char* nl = static_cast<const char*>(std::memchr(start, '\n', len_ - pos_));
                if (nl != nullptr) {
                    out_begin = start;
                    out_end = nl;
                    if (out_end > out_begin && *(out_end - 1) == '\r') --out_end;
                    pos_ = static_cast<std::size_t>((nl - buf_.data()) + 1);
                    return true;
                }
            }

            if (eof_) {
                if (pos_ < len_) {
                    out_begin = buf_.data() + pos_;
                    out_end = buf_.data() + len_;
                    if (out_end > out_begin && *(out_end - 1) == '\r') --out_end;
                    pos_ = len_;
                    return true;
                }
                return false;
            }

            // Shift remaining partial line to start of buffer
            const std::size_t rem = len_ - pos_;
            if (rem > 0 && pos_ > 0) {
                std::memmove(buf_.data(), buf_.data() + pos_, rem);
            }
            pos_ = 0;
            len_ = rem;

            // Grow buffer if a single line fills it
            if (len_ == buf_.size()) {
                buf_.resize(buf_.size() * 2);
            }

            const std::size_t nread = std::fread(buf_.data() + len_, 1, buf_.size() - len_, fp_);
            if (nread == 0) {
                eof_ = true;
            } else {
                len_ += nread;
            }
        }
    }

private:
    FILE* fp_ = nullptr;
    const char* mem_data_ = nullptr;
    std::vector<char> buf_;
    std::size_t pos_ = 0;
    std::size_t len_ = 0;
    bool eof_ = false;
};

inline int split_ws_sv(const char* p, const char* end, std::string_view* out, int max_tokens) {
    int count = 0;
    while (p < end && count < max_tokens) {
        while (p < end && (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\v' || *p == '\f')) ++p;
        if (p >= end) break;
        const char* start = p;
        while (p < end && *p != ' ' && *p != '\t' && *p != '\r' && *p != '\v' && *p != '\f') ++p;
        out[count++] = std::string_view(start, static_cast<std::size_t>(p - start));
    }
    return count;
}

inline bool is_uint_sv(std::string_view sv) {
    if (sv.empty()) return false;
    for (char c : sv) {
        if (c < '0' || c > '9') return false;
    }
    return true;
}

inline bool fast_parse_int(std::string_view sv, int& out) {
    if (sv.empty()) return false;
    const char* p = sv.data();
    const char* end = p + sv.size();
    bool neg = false;
    if (*p == '-') {
        neg = true;
        ++p;
    } else if (*p == '+') {
        ++p;
    }
    if (p == end) return false;
    std::int64_t val = 0;
    while (p < end) {
        unsigned int d = static_cast<unsigned int>(*p - '0');
        if (d > 9u) return false;
        val = val * 10 + static_cast<std::int64_t>(d);
        ++p;
    }
    out = static_cast<int>(neg ? -val : val);
    return true;
}

inline bool fast_parse_double(std::string_view sv, double& out) {
    if (sv.empty()) return false;
    const char* p = sv.data();
    const char* end = p + sv.size();
    bool neg = false;
    if (*p == '-') {
        neg = true;
        ++p;
    } else if (*p == '+') {
        ++p;
    }
    if (p == end) return false;

    std::uint64_t mant = 0;
    int digits = 0;
    int frac_digits = 0;
    bool seen_digit = false;

    while (p < end) {
        unsigned int d = static_cast<unsigned int>(*p - '0');
        if (d > 9u) break;
        seen_digit = true;
        if (digits < 18) {
            mant = mant * 10ULL + d;
            ++digits;
        } else {
            // Too many significant digits: fallback to strtod for exact rounding
            std::string tmp(sv);
            char* e = nullptr;
            out = std::strtod(tmp.c_str(), &e);
            return e == tmp.c_str() + tmp.size();
        }
        ++p;
    }

    if (p < end && *p == '.') {
        ++p;
        while (p < end) {
            unsigned int d = static_cast<unsigned int>(*p - '0');
            if (d > 9u) break;
            seen_digit = true;
            if (digits < 18) {
                mant = mant * 10ULL + d;
                ++digits;
                ++frac_digits;
            } else {
                std::string tmp(sv);
                char* e = nullptr;
                out = std::strtod(tmp.c_str(), &e);
                return e == tmp.c_str() + tmp.size();
            }
            ++p;
        }
    }

    if (!seen_digit) {
        std::string tmp(sv);
        char* e = nullptr;
        out = std::strtod(tmp.c_str(), &e);
        return e != tmp.c_str() && e == tmp.c_str() + tmp.size();
    }

    int exp10 = -frac_digits;
    if (p < end && (*p == 'e' || *p == 'E')) {
        ++p;
        bool exp_neg = false;
        if (p < end && *p == '-') {
            exp_neg = true;
            ++p;
        } else if (p < end && *p == '+') {
            ++p;
        }
        if (p == end) return false;
        int e_val = 0;
        while (p < end) {
            unsigned int d = static_cast<unsigned int>(*p - '0');
            if (d > 9u) return false;
            if (e_val < 10000) e_val = e_val * 10 + static_cast<int>(d);
            ++p;
        }
        exp10 += exp_neg ? -e_val : e_val;
    }

    if (p != end) return false;

    static constexpr double kPow10Pos[23] = {
        1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,  1e8,  1e9,  1e10, 1e11,
        1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22
    };

    double val = static_cast<double>(mant);
    if (exp10 > 0) {
        if (exp10 <= 22) {
            val *= kPow10Pos[exp10];
        } else {
            val *= std::pow(10.0, exp10);
        }
    } else if (exp10 < 0) {
        int nexp = -exp10;
        if (nexp <= 22) {
            val /= kPow10Pos[nexp];
        } else {
            val *= std::pow(10.0, exp10);
        }
    }
    out = neg ? -val : val;
    return true;
}

inline bool read_raw_xyz_frame(FastLineReader& reader, std::string& out) {
    out.clear();
    const char* lb = nullptr;
    const char* le = nullptr;
    std::string_view tok[8];
    int natoms = 0;

    while (reader.next_line(lb, le)) {
        const int ntok = split_ws_sv(lb, le, tok, 4);
        if (ntok == 0 || tok[0][0] == '#') continue;
        if (ntok == 1 && is_uint_sv(tok[0])) {
            fast_parse_int(tok[0], natoms);
            out.append(lb, static_cast<std::size_t>(le - lb));
            out.push_back('\n');
            break;
        }
    }
    if (natoms <= 0) return false;

    // Comment line (or first atom line for legacy comment-less XYZ)
    if (!reader.next_line(lb, le)) return true;  // send count-only tail to the frame validator
    out.append(lb, static_cast<std::size_t>(le - lb));
    out.push_back('\n');

    int read_atoms = 0;
    {
        std::string_view comment(lb, static_cast<std::size_t>(le - lb));
        if (!comment.empty() && comment[0] != '#' && comment.find('=') == std::string_view::npos) {
            const int ntok = split_ws_sv(lb, le, tok, 8);
            double d1 = 0.0, d2 = 0.0, d3 = 0.0;
            if (ntok >= 4 && fast_parse_double(tok[1], d1) &&
                fast_parse_double(tok[2], d2) && fast_parse_double(tok[3], d3)) {
                read_atoms = 1;
            }
        }
    }

    while (read_atoms < natoms && reader.next_line(lb, le)) {
        // Skip empty or comment lines just like load_xyz
        const char* p = lb;
        while (p < le && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
        if (p == le || *p == '#') continue;
        out.append(lb, static_cast<std::size_t>(le - lb));
        out.push_back('\n');
        ++read_atoms;
    }
    return true;
}

inline bool read_raw_lammpstrj_frame(FastLineReader& reader, std::string& out) {
    out.clear();
    const char* lb = nullptr;
    const char* le = nullptr;
    std::string_view tok[8];
    int natoms = 0;
    bool found_atoms_header = false;

    while (reader.next_line(lb, le)) {
        out.append(lb, static_cast<std::size_t>(le - lb));
        out.push_back('\n');

        const int ntok = split_ws_sv(lb, le, tok, 4);
        if (ntok >= 2 && tok[0] == "ITEM:") {
            if (tok[1] == "NUMBER") {
                if (!reader.next_line(lb, le)) return false;
                out.append(lb, static_cast<std::size_t>(le - lb));
                out.push_back('\n');
                std::string_view ctok[4];
                if (split_ws_sv(lb, le, ctok, 4) > 0) fast_parse_int(ctok[0], natoms);
            } else if (tok[1] == "ATOMS") {
                found_atoms_header = true;
                break;
            }
        }
    }
    if (natoms <= 0) return false;
    if (!found_atoms_header) return true;

    int read_atoms = 0;
    while (read_atoms < natoms && reader.next_line(lb, le)) {
        const char* p = lb;
        while (p < le && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
        if (p == le) continue;
        out.append(lb, static_cast<std::size_t>(le - lb));
        out.push_back('\n');
        ++read_atoms;
    }
    return true;
}

class MmapFile {
public:
    explicit MmapFile(const std::string& path) {
#ifdef REAX_HAS_MMAP
        int fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0) return;
        struct stat st {};
        if (::fstat(fd, &st) == 0 && st.st_size > 0) {
            void* p = ::mmap(nullptr, static_cast<std::size_t>(st.st_size), PROT_READ, MAP_PRIVATE, fd, 0);
            if (p != MAP_FAILED) {
                data_ = static_cast<const char*>(p);
                size_ = static_cast<std::size_t>(st.st_size);
                ::madvise(p, size_, MADV_SEQUENTIAL);
            }
        }
        ::close(fd);
#else
        (void)path;
#endif
    }

    ~MmapFile() {
#ifdef REAX_HAS_MMAP
        if (data_ != nullptr && size_ > 0) {
            ::munmap(const_cast<char*>(data_), size_);
        }
#endif
    }

    MmapFile(const MmapFile&) = delete;
    MmapFile& operator=(const MmapFile&) = delete;

    bool valid() const noexcept { return data_ != nullptr && size_ > 0; }
    const char* data() const noexcept { return data_; }
    std::size_t size() const noexcept { return size_; }

private:
    const char* data_ = nullptr;
    std::size_t size_ = 0;
};

struct RawFrameSlice {
    const char* data = nullptr;
    std::size_t size = 0;
};

// Zero-copy frame slicer over a memory-mapped XYZ file.
inline bool slice_xyz_frame(const char*& cur, const char* end, RawFrameSlice& out) {
    auto next_line_mem = [&](const char*& lb, const char*& le) -> bool {
        if (cur >= end) return false;
        lb = cur;
        const char* nl = static_cast<const char*>(std::memchr(cur, '\n', static_cast<std::size_t>(end - cur)));
        if (nl) {
            le = nl;
            cur = nl + 1;
        } else {
            le = end;
            cur = end;
        }
        if (le > lb && *(le - 1) == '\r') --le;
        return true;
    };

    const char* lb = nullptr;
    const char* le = nullptr;
    const char* frame_start = nullptr;
    std::string_view tok[8];
    int natoms = 0;

    while (next_line_mem(lb, le)) {
        const int ntok = split_ws_sv(lb, le, tok, 4);
        if (ntok == 0 || tok[0][0] == '#') continue;
        if (ntok == 1 && is_uint_sv(tok[0])) {
            fast_parse_int(tok[0], natoms);
            frame_start = lb;
            break;
        }
    }
    if (natoms <= 0 || frame_start == nullptr) return false;

    if (!next_line_mem(lb, le)) {
        out = {frame_start, static_cast<std::size_t>(cur - frame_start)};
        return true;
    }

    int read_atoms = 0;
    {
        std::string_view comment(lb, static_cast<std::size_t>(le - lb));
        if (!comment.empty() && comment[0] != '#' && comment.find('=') == std::string_view::npos) {
            const int ntok = split_ws_sv(lb, le, tok, 8);
            double d1 = 0.0, d2 = 0.0, d3 = 0.0;
            if (ntok >= 4 && fast_parse_double(tok[1], d1) &&
                fast_parse_double(tok[2], d2) && fast_parse_double(tok[3], d3)) {
                read_atoms = 1;
            }
        }
    }

    while (read_atoms < natoms && next_line_mem(lb, le)) {
        const char* p = lb;
        while (p < le && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
        if (p == le || *p == '#') continue;
        ++read_atoms;
    }

    out.data = frame_start;
    out.size = static_cast<std::size_t>(cur - frame_start);
    return true;
}

// Zero-copy frame slicer over a memory-mapped LAMMPS dump file.
inline bool slice_lammpstrj_frame(const char*& cur, const char* end, RawFrameSlice& out) {
    auto next_line_mem = [&](const char*& lb, const char*& le) -> bool {
        if (cur >= end) return false;
        lb = cur;
        const char* nl = static_cast<const char*>(std::memchr(cur, '\n', static_cast<std::size_t>(end - cur)));
        if (nl) {
            le = nl;
            cur = nl + 1;
        } else {
            le = end;
            cur = end;
        }
        if (le > lb && *(le - 1) == '\r') --le;
        return true;
    };

    const char* lb = nullptr;
    const char* le = nullptr;
    const char* frame_start = cur;
    std::string_view tok[8];
    int natoms = 0;
    bool found_atoms_header = false;

    while (next_line_mem(lb, le)) {
        const int ntok = split_ws_sv(lb, le, tok, 4);
        if (ntok >= 2 && tok[0] == "ITEM:") {
            if (tok[1] == "NUMBER") {
                if (!next_line_mem(lb, le)) return false;
                std::string_view ctok[4];
                if (split_ws_sv(lb, le, ctok, 4) > 0) fast_parse_int(ctok[0], natoms);
            } else if (tok[1] == "ATOMS") {
                found_atoms_header = true;
                break;
            }
        }
    }
    if (natoms <= 0) return false;
    if (!found_atoms_header) {
        out = {frame_start, static_cast<std::size_t>(cur - frame_start)};
        return true;
    }

    int read_atoms = 0;
    while (read_atoms < natoms && next_line_mem(lb, le)) {
        const char* p = lb;
        while (p < le && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
        if (p == le) continue;
        ++read_atoms;
    }

    out.data = frame_start;
    out.size = static_cast<std::size_t>(cur - frame_start);
    return true;
}
