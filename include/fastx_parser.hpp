#pragma once

// fastx-parser - a small and fast FASTA/FASTQ chunk feeder, API-compatible with
// FQFeeder (https://github.com/rob-p/FQFeeder).
//
//   fastx_parser::parser<fastx_parser::read_seq> p(files, num_consumers, num_parsers);
//   p.start();
//   // in each consumer thread:
//   auto rg = p.get_read_group();
//   while (p.refill(rg)) {
//       for (auto const& record : rg) { use(record.name, record.seq, record.qual); }
//   }
//   p.stop();
//
// Design: one producer thread per file (pair) decompresses with ISA-L's
// isal_inflate (or zlib, if built with FASTX_PARSER_USE_ZLIB) and only finds
// chunk boundaries, by counting newlines; it never looks at single records.
// Consumers take raw chunks from a queue and parse them into reused record
// buffers, so record splitting and copying run in parallel on all consumer
// threads and the serial producer does the minimum possible work per byte.
// All buffers (chunks, records, their strings) are recycled through the
// queues: after warm-up the parser allocates nothing.
//
// File format support: FASTA (multi-line sequences, CRLF, missing final
// newline are fine) and four-line FASTQ records, the universal machine
// format. Multi-line FASTQ is rejected with an error, not misparsed.
// Gzipped (also multi-member: bgzip, concatenated gzip) and plain files are
// detected from their content, whatever the extension.

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <deque>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#ifdef FASTX_PARSER_USE_ZLIB
#include <zlib.h>
#else
#include <igzip_lib.h>
#endif

namespace fastx_parser {

struct read_seq {
    std::string name;
    std::string comment;
    std::string seq;
    std::string qual;
    void clear() {
        name.clear();
        comment.clear();
        seq.clear();
        qual.clear();
    }
};

struct read_pair {
    read_seq first;
    read_seq second;
};

struct chunk_offset {
    uint32_t file_idx{0};
    uint32_t frag_idx{0};
};

namespace detail {

/* Decompressing file reader: gzip (multi-member) or plain, by content. */
#ifdef FASTX_PARSER_USE_ZLIB

class gz_in {
public:
    ~gz_in() { close(); }
    bool open(std::string const& path, std::string& err) {
        gz_ = gzopen(path.c_str(), "rb");
        if (!gz_) {
            err = "cannot open file '" + path + "'";
            return false;
        }
        gzbuffer(gz_, 1u << 20);
        return true;
    }
    /* > 0: bytes produced; 0: end of stream; < 0: error (err is set). */
    long read(char* dst, size_t cap, std::string& err) {
        int n = gzread(gz_, dst, static_cast<unsigned>(cap));
        if (n < 0) {
            int e = 0;
            const char* msg = gzerror(gz_, &e);
            err = msg ? msg : "gzip decompression failed";
        }
        return n;
    }
    void close() {
        if (gz_) {
            gzclose(gz_);
            gz_ = nullptr;
        }
    }

private:
    gzFile gz_ = nullptr;
};

#else  // ISA-L backend (the default)

class gz_in {
public:
    ~gz_in() { close(); }

    bool open(std::string const& path, std::string& err) {
        path_ = path;
        f_ = std::fopen(path.c_str(), "rb");
        if (!f_) {
            err = "cannot open file '" + path + "'";
            return false;
        }
        in_.resize(1u << 20);
        isal_inflate_init(&st_);
        st_.crc_flag = ISAL_GZIP;
        if (!fill(err) && !err.empty()) return false;
        gz_ = avail() >= 2 && in_[pos_] == 0x1f && in_[pos_ + 1] == 0x8b;
        return true;
    }

    /* > 0: bytes produced; 0: end of stream; < 0: error (err is set). */
    long read(char* dst, size_t cap, std::string& err) {
        if (!gz_) { /* not gzip: pass bytes through unchanged */
            size_t n = std::min(avail(), cap);
            std::memcpy(dst, in_.data() + pos_, n);
            pos_ += n;
            if (n < cap) {
                size_t got = std::fread(dst + n, 1, cap - n, f_);
                if (got == 0 && std::ferror(f_)) {
                    err = "cannot read file '" + path_ + "'";
                    return -1;
                }
                n += got;
            }
            return static_cast<long>(n);
        }
        size_t produced = 0;
        while (produced < cap && !eos_) {
            if (avail() == 0 && !fill(err)) {
                if (!err.empty()) return -1;
                /* true end of input: fine after a member, truncated inside one */
                if (st_.block_state != ISAL_BLOCK_FINISH) {
                    err = "truncated gzip file '" + path_ + "'";
                    return -1;
                }
                eos_ = true;
                break;
            }
            st_.next_in = in_.data() + pos_;
            st_.avail_in = static_cast<uint32_t>(avail());
            st_.next_out = reinterpret_cast<uint8_t*>(dst) + produced;
            st_.avail_out = static_cast<uint32_t>(cap - produced);
            int rc = isal_inflate(&st_);
            pos_ = len_ - st_.avail_in;
            produced = cap - st_.avail_out;
            if (rc != ISAL_DECOMP_OK && rc != ISAL_END_INPUT) {
                err = "gzip decompression failed (ISA-L error " + std::to_string(rc) +
                      ") in file '" + path_ + "'";
                return -1;
            }
            if (st_.block_state == ISAL_BLOCK_FINISH) {
                /* end of one gzip member: another may follow (bgzip, cat a.gz b.gz) */
                if (avail() < 2) {
                    fill(err);
                    if (!err.empty()) return -1;
                }
                if (avail() >= 2 && in_[pos_] == 0x1f && in_[pos_ + 1] == 0x8b) {
                    isal_inflate_reset(&st_);
                    st_.crc_flag = ISAL_GZIP;
                } else { /* trailing non-gzip bytes: ignored, as gzread does */
                    eos_ = true;
                }
            }
        }
        return static_cast<long>(produced);
    }

    void close() {
        if (f_) {
            std::fclose(f_);
            f_ = nullptr;
        }
    }

private:
    size_t avail() const { return len_ - pos_; }

    /* Move pending input to the front and read more. False: nothing was
       added (end of file, or error with err set). */
    bool fill(std::string& err) {
        if (pos_ > 0) {
            std::memmove(in_.data(), in_.data() + pos_, len_ - pos_);
            len_ -= pos_;
            pos_ = 0;
        }
        size_t got = std::fread(in_.data() + len_, 1, in_.size() - len_, f_);
        if (got == 0 && std::ferror(f_)) {
            err = "cannot read file '" + path_ + "'";
            return false;
        }
        len_ += got;
        return got > 0;
    }

    FILE* f_ = nullptr;
    std::string path_;
    std::vector<uint8_t> in_;
    size_t pos_ = 0, len_ = 0;
    inflate_state st_{};
    bool gz_ = false;  /* gzip, or plain passthrough */
    bool eos_ = false; /* decompressed stream exhausted */
};

#endif

/* A decompressed stream cut at record boundaries. The producer only counts
   newlines (4 per FASTQ record; a line starting with '>' opens a FASTA
   record): single memchr passes, no per-record work. */
class gz_source {
public:
    bool open(std::string const& path, std::string& err) {
        path_ = path;
        if (!in_.open(path, err)) return false;
        buf_.resize(1u << 20);
        refill(err);
        if (!err.empty()) return false;
        while (begin_ < end_ && (buf_[begin_] == '\n' || buf_[begin_] == '\r')) ++begin_;
        scan_ = rec_start_ = begin_;
        if (begin_ == end_) { /* empty file: served as zero records */
            fastq_ = false;
            return true;
        }
        if (buf_[begin_] == '@') {
            fastq_ = true;
        } else if (buf_[begin_] == '>') {
            fastq_ = false;
        } else {
            err = "file '" + path + "' is neither FASTA nor FASTQ";
            return false;
        }
        return true;
    }

    bool fastq() const { return fastq_; }

    /* Appends to `out` the next `max_records` complete records, fewer if the
       stream ends or (once at least one record is there) `soft_cap` appended
       bytes are reached. Returns the number of records appended, 0 at end of
       stream, -1 on error (err set). */
    long next_records(std::vector<char>& out, uint32_t max_records, size_t soft_cap,
                      std::string& err) {
        uint32_t count = 0;
        for (;;) {
            size_t emit_end = 0;
            bool hit = fastq_ ? scan_fastq(count, max_records, soft_cap, emit_end)
                              : scan_fasta(count, max_records, soft_cap, emit_end);
            if (hit) {
                emit(out, emit_end);
                return count;
            }
            if (!eof_) {
                if (!refill(err)) {
                    if (!err.empty()) return -1;
                }
                continue;
            }
            /* end of file: whatever remains after the last boundary */
            bool tail = false; /* any real content after the last complete record? */
            for (size_t i = rec_start_; i < end_; ++i) {
                char c = buf_[i];
                if (c != '\n' && c != '\r' && c != ' ' && c != '\t') {
                    tail = true;
                    break;
                }
            }
            if (fastq_) {
                if (tail) {
                    err = "truncated FASTQ record at the end of file '" + path_ + "'";
                    return -1;
                }
                emit(out, rec_start_);
            } else {
                if (tail) ++count; /* the last record ends at end of file */
                emit(out, tail ? end_ : rec_start_);
            }
            begin_ = scan_ = rec_start_ = end_; /* drop trailing whitespace */
            return count;
        }
    }

private:
    /* Scan unseen bytes; true when the chunk may be emitted at emit_end. */
    bool scan_fastq(uint32_t& count, uint32_t max_records, size_t soft_cap, size_t& emit_end) {
        while (scan_ < end_) {
            const char* p =
                static_cast<const char*>(std::memchr(buf_.data() + scan_, '\n', end_ - scan_));
            if (!p) {
                scan_ = end_;
                return false;
            }
            scan_ = static_cast<size_t>(p - buf_.data()) + 1;
            if (++nl_ == 4) { /* a record ends every 4 lines */
                nl_ = 0;
                rec_start_ = scan_;
                if (++count == max_records || scan_ - begin_ >= soft_cap) {
                    emit_end = scan_;
                    return true;
                }
            }
        }
        return false;
    }

    bool scan_fasta(uint32_t& count, uint32_t max_records, size_t soft_cap, size_t& emit_end) {
        while (scan_ < end_) {
            const char* p =
                static_cast<const char*>(std::memchr(buf_.data() + scan_, '\n', end_ - scan_));
            if (!p) {
                scan_ = end_;
                return false;
            }
            size_t pos = static_cast<size_t>(p - buf_.data()) + 1;
            if (pos == end_ && !eof_) {
                /* cannot yet see whether a new record starts after this newline */
                scan_ = pos - 1;
                return false;
            }
            scan_ = pos;
            if (pos < end_ && buf_[pos] == '>') { /* a record ends where the next begins */
                rec_start_ = pos;
                if (++count == max_records || pos - begin_ >= soft_cap) {
                    emit_end = pos;
                    return true;
                }
            }
        }
        return false;
    }

    void emit(std::vector<char>& out, size_t emit_end) {
        out.insert(out.end(), buf_.data() + begin_, buf_.data() + emit_end);
        begin_ = emit_end;
    }

    /* Compact, grow if full, read more. On end of file, makes sure the data
       ends with a newline, so scanners and parsers see complete lines. */
    bool refill(std::string& err) {
        if (eof_) return false;
        if (begin_ > 0) {
            std::memmove(buf_.data(), buf_.data() + begin_, end_ - begin_);
            end_ -= begin_;
            scan_ -= begin_;
            rec_start_ -= begin_;
            begin_ = 0;
        }
        if (end_ + 1 >= buf_.size()) buf_.resize(buf_.size() * 2);
        long n = in_.read(buf_.data() + end_, buf_.size() - end_ - 1, err);
        if (n < 0) return false;
        if (n == 0) {
            eof_ = true;
            if (end_ > begin_ && buf_[end_ - 1] != '\n') buf_[end_++] = '\n';
            return false;
        }
        end_ += static_cast<size_t>(n);
        return true;
    }

    gz_in in_;
    std::string path_;
    std::vector<char> buf_;
    size_t begin_ = 0;     /* start of bytes not yet emitted */
    size_t end_ = 0;       /* end of valid bytes */
    size_t scan_ = 0;      /* scanning frontier */
    size_t rec_start_ = 0; /* start of the current (incomplete) record */
    uint32_t nl_ = 0;      /* newlines seen in the current FASTQ record */
    bool eof_ = false;
    bool fastq_ = false;
};

/* ---- consumer-side parsing of a chunk's raw bytes into records ---- */

inline const char* find_nl(const char* p, const char* end) {
    const char* q = static_cast<const char*>(std::memchr(p, '\n', end - p));
    return q ? q : end;
}

inline size_t line_len(const char* p, const char* nl) {
    size_t n = static_cast<size_t>(nl - p);
    if (n > 0 && p[n - 1] == '\r') --n;
    return n;
}

inline const char* parse_header(const char* p, const char* end, read_seq& r) {
    const char* nl = find_nl(p, end);
    const char* h = p + 1; /* skip '@' or '>' */
    size_t len = line_len(h, nl);
    size_t i = 0;
    while (i < len && h[i] != ' ' && h[i] != '\t') ++i;
    r.name.assign(h, i);
    if (i < len) {
        r.comment.assign(h + i + 1, len - i - 1);
    } else {
        r.comment.clear();
    }
    return nl == end ? end : nl + 1;
}

[[noreturn]] inline void bad_record(const char* what) {
    throw std::range_error(std::string("Error reading from the FASTA/Q stream: ") + what +
                           ". Make sure the file is valid.");
}

inline const char* parse_one(const char* p, const char* end, read_seq& r, bool fastq) {
    if (fastq) {
        if (p == end || *p != '@') bad_record("malformed FASTQ record");
        p = parse_header(p, end, r);
        const char* nl = find_nl(p, end);
        r.seq.assign(p, line_len(p, nl));
        p = nl == end ? end : nl + 1;
        if (p == end || *p != '+') bad_record("malformed FASTQ record (multi-line "
                                              "sequences are not supported in FASTQ)");
        nl = find_nl(p, end);
        p = nl == end ? end : nl + 1;
        nl = find_nl(p, end);
        r.qual.assign(p, line_len(p, nl));
        p = nl == end ? end : nl + 1;
        if (r.qual.size() != r.seq.size()) bad_record("truncated quality string");
        return p;
    }
    if (p == end || *p != '>') bad_record("malformed FASTA record");
    p = parse_header(p, end, r);
    r.seq.clear();
    r.qual.clear();
    while (p != end && *p != '>') {
        const char* nl = find_nl(p, end);
        r.seq.append(p, line_len(p, nl));
        p = nl == end ? end : nl + 1;
    }
    return p;
}

} // namespace detail

template <typename T> struct read_chunk {
    std::vector<char> buf, buf2; /* raw bytes (buf2: right end of a pair) */
    std::vector<T> records;      /* parsed records; storage is recycled */
    uint32_t nrec = 0;
    bool fastq = false, fastq2 = false;
    chunk_offset off;
};

namespace detail {

template <typename T> class chunk_queue {
public:
    void push(std::unique_ptr<read_chunk<T>> c) {
        {
            std::lock_guard<std::mutex> lock(m_);
            q_.push_back(std::move(c));
        }
        cv_.notify_one();
    }
    /* Wait for a chunk. */
    std::unique_ptr<read_chunk<T>> pop() {
        std::unique_lock<std::mutex> lock(m_);
        cv_.wait(lock, [&] { return !q_.empty(); });
        return take();
    }
    /* Wait for a chunk or for all producers to be done; nullptr when done. */
    std::unique_ptr<read_chunk<T>> pop_or_done(uint32_t const& active) {
        std::unique_lock<std::mutex> lock(m_);
        cv_.wait(lock, [&] { return !q_.empty() || active == 0; });
        return q_.empty() ? nullptr : take();
    }
    /* Producers call this once, when they exit (active is guarded by m_). */
    void retire_producer(uint32_t& active) {
        {
            std::lock_guard<std::mutex> lock(m_);
            --active;
        }
        cv_.notify_all();
    }

private:
    std::unique_ptr<read_chunk<T>> take() {
        auto c = std::move(q_.front());
        q_.pop_front();
        return c;
    }
    std::deque<std::unique_ptr<read_chunk<T>>> q_;
    std::mutex m_;
    std::condition_variable cv_;
};

inline void parse_records(std::vector<char> const& buf, uint32_t nrec, bool fastq, read_seq* out) {
    const char* p = buf.data();
    const char* end = p + buf.size();
    for (uint32_t i = 0; i != nrec; ++i) p = parse_one(p, end, out[i], fastq);
}

} // namespace detail

template <typename T> class read_group {
public:
    read_group() = default;
    typename std::vector<T>::iterator begin() { return chunk_->records.begin(); }
    typename std::vector<T>::iterator end() { return chunk_->records.begin() + chunk_->nrec; }
    size_t size() const { return chunk_ ? chunk_->nrec : 0; }
    T& operator[](size_t i) { return chunk_->records[i]; }
    bool empty() const { return chunk_ == nullptr; }
    chunk_offset chunk_frag_offset() const { return chunk_->off; }

private:
    template <typename U> friend class parser;
    std::unique_ptr<read_chunk<T>> chunk_;
};

template <typename T> class parser {
    static constexpr bool paired = std::is_same<T, read_pair>::value;
    /* Long reads: cut a chunk early rather than hold chunk_size of them. */
    static constexpr size_t soft_cap_bytes = size_t(1) << 22;

public:
    parser(std::vector<std::string> files, uint32_t num_consumers, uint32_t num_parsers = 1,
                uint32_t chunk_size = 1000)
        : parser(std::move(files), {}, num_consumers, num_parsers, chunk_size) {}

    parser(std::vector<std::string> files, std::vector<std::string> files2,
                uint32_t num_consumers, uint32_t num_parsers = 1, uint32_t chunk_size = 1000)
        : files_(std::move(files)), files2_(std::move(files2)),
          num_parsers_(std::min<uint32_t>(std::max<uint32_t>(num_parsers, 1),
                                          std::max<size_t>(files_.size(), 1))),
          chunk_records_(std::max<uint32_t>(chunk_size, 1)) {
        uint32_t num_chunks = 4 * std::max<uint32_t>(num_consumers, 1);
        for (uint32_t i = 0; i != num_chunks; ++i) {
            free_q_.push(std::unique_ptr<read_chunk<T>>(new read_chunk<T>()));
        }
    }

    ~parser() {
        if (active_) {
            std::fprintf(stderr, "parser destroyed while still active: "
                                 "call stop() before it leaves scope!\n");
            stop();
        }
    }

    parser(parser const&) = delete;
    parser& operator=(parser const&) = delete;

    bool start() {
        if (active_) return false;
        if (paired) {
            if (files_.size() != files2_.size()) {
                throw std::invalid_argument("There should be the same number of files "
                                            "for the left and right reads");
            }
            for (size_t i = 0; i != files_.size(); ++i) {
                if (files_[i] == files2_[i]) {
                    throw std::invalid_argument("You provided the same file " + files_[i] +
                                                " as both a left and right file");
                }
            }
        }
        active_ = true;
        num_parsing_ = num_parsers_;
        errors_.assign(num_parsers_, "");
        for (uint32_t i = 0; i != num_parsers_; ++i) {
            threads_.emplace_back([this, i] {
                try {
                    produce();
                } catch (std::exception const& e) { errors_[i] = e.what(); }
                full_q_.retire_producer(num_parsing_);
            });
        }
        return true;
    }

    bool stop() {
        if (!active_) return false;
        for (auto& t : threads_) t.join();
        threads_.clear();
        active_ = false;
        for (auto const& e : errors_) {
            if (!e.empty()) throw std::range_error(e);
        }
        return true;
    }

    read_group<T> get_read_group() { return {}; }

    bool refill(read_group<T>& rg) {
        finished_with_group(rg);
        rg.chunk_ = full_q_.pop_or_done(num_parsing_);
        if (!rg.chunk_) return false;
        parse_chunk(*rg.chunk_);
        return true;
    }

    void finished_with_group(read_group<T>& rg) {
        if (!rg.empty()) free_q_.push(std::move(rg.chunk_));
    }

    /* FQFeeder-compatible spellings. */
    read_group<T> getReadGroup() { return get_read_group(); }
    void finishedWithGroup(read_group<T>& rg) { finished_with_group(rg); }

private:
    void produce() {
        std::string err;
        uint32_t fn;
        while ((fn = next_file_.fetch_add(1)) < files_.size()) {
            detail::gz_source s1, s2;
            if (!s1.open(files_[fn], err)) throw std::range_error(err);
            if (paired && !s2.open(files2_[fn], err)) throw std::range_error(err);
            uint64_t rec = 0;
            for (;;) {
                auto c = free_q_.pop();
                c->buf.clear();
                c->buf2.clear();
                long n = s1.next_records(c->buf, chunk_records_, soft_cap_bytes, err);
                long n2 = 0;
                if (paired && n > 0) {
                    /* the right file must yield exactly as many records */
                    n2 = s2.next_records(c->buf2, static_cast<uint32_t>(n), size_t(-1), err);
                    if (n2 >= 0 && n2 < n) n = n2; /* shorter right file: stop at the pair */
                }
                if (n < 0 || n2 < 0) {
                    free_q_.push(std::move(c));
                    throw std::range_error(err);
                }
                if (n == 0) {
                    free_q_.push(std::move(c));
                    break;
                }
                c->nrec = static_cast<uint32_t>(n);
                c->fastq = s1.fastq();
                c->fastq2 = s2.fastq();
                c->off.file_idx = fn;
                c->off.frag_idx = static_cast<uint32_t>(rec);
                rec += static_cast<uint64_t>(n);
                full_q_.push(std::move(c));
            }
        }
    }

    void parse_chunk(read_chunk<T>& c) {
        if (c.records.size() < c.nrec) c.records.resize(c.nrec);
        parse_chunk_impl(c);
    }

    void parse_chunk_impl(read_chunk<read_seq>& c) {
        detail::parse_records(c.buf, c.nrec, c.fastq, c.records.data());
    }

    void parse_chunk_impl(read_chunk<read_pair>& c) {
        const char* p = c.buf.data();
        const char* end = p + c.buf.size();
        const char* p2 = c.buf2.data();
        const char* end2 = p2 + c.buf2.size();
        for (uint32_t i = 0; i != c.nrec; ++i) {
            p = detail::parse_one(p, end, c.records[i].first, c.fastq);
            p2 = detail::parse_one(p2, end2, c.records[i].second, c.fastq2);
        }
    }

    std::vector<std::string> files_, files2_;
    uint32_t num_parsers_;
    uint32_t chunk_records_;
    uint32_t num_parsing_ = 0; /* guarded by full_q_'s mutex */
    std::atomic<uint32_t> next_file_{0};
    std::vector<std::thread> threads_;
    std::vector<std::string> errors_;
    detail::chunk_queue<T> free_q_, full_q_;
    bool active_ = false;
};

/* FQFeeder-compatible aliases: with these, code written for FQFeeder
   (https://github.com/rob-p/FQFeeder) compiles unchanged. Delete this block
   (and the two camelCase methods of `parser`) if you do not need that. */
using ReadSeq = read_seq;
using ReadPair = read_pair;
using ReadQual = read_seq;
using ReadQualPair = read_pair;
using ChunkFragOffset = chunk_offset;
template <typename T> using ReadChunk = read_chunk<T>;
template <typename T> using ReadGroup = read_group<T>;
template <typename T> using FastxParser = parser<T>;

} // namespace fastx_parser
