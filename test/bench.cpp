/* Parse FASTA/FASTQ files and print record counts, byte counts and an
 * order-independent checksum, with timing. Used both as a benchmark and as a
 * correctness check: the same source compiles against FQFeeder (which is why
 * it uses the FQFeeder spellings of the API, aliased by fastx_parser.hpp),
 * and test/gen.py computes the same checksum in pure Python.
 *
 *   bench [-t consumers] [-p parsers] [-c chunk_size] [-2 right.fq ...] file [file ...]
 */

#include "fastx_parser.hpp"

#include <chrono>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace {

struct stats {
    uint64_t records = 0;
    uint64_t seq_bytes = 0;
    uint64_t name_bytes = 0;
    uint64_t qual_bytes = 0;
    uint64_t checksum = 0; /* sum of per-record FNV-1a hashes: order-independent */
};

inline uint64_t fnv1a(uint64_t h, const char* p, size_t n) {
    for (size_t i = 0; i != n; ++i) {
        h ^= static_cast<unsigned char>(p[i]);
        h *= 1099511628211ull;
    }
    return h;
}

inline uint64_t fnv1a(uint64_t h, char c) { return fnv1a(h, &c, 1); }

inline uint64_t hash_read(uint64_t h, fastx_parser::ReadSeq const& r) {
    h = fnv1a(h, r.name.data(), r.name.size());
    h = fnv1a(h, '\x01');
    h = fnv1a(h, r.seq.data(), r.seq.size());
    h = fnv1a(h, '\x02');
    h = fnv1a(h, r.qual.data(), r.qual.size());
    return h;
}

bool count_only = false; /* -n: skip the checksum, measure feeding speed */

inline void consume(fastx_parser::ReadSeq const& r, stats& s) {
    s.records += 1;
    s.name_bytes += r.name.size();
    s.seq_bytes += r.seq.size();
    s.qual_bytes += r.qual.size();
    if (!count_only) s.checksum += hash_read(14695981039346656037ull, r);
}

inline void consume(fastx_parser::ReadPair const& r, stats& s) {
    s.records += 1;
    s.name_bytes += r.first.name.size() + r.second.name.size();
    s.seq_bytes += r.first.seq.size() + r.second.seq.size();
    s.qual_bytes += r.first.qual.size() + r.second.qual.size();
    if (!count_only) {
        uint64_t h = hash_read(14695981039346656037ull, r.first);
        h = fnv1a(h, '\x03');
        s.checksum += hash_read(h, r.second);
    }
}

template <typename T>
int run(std::vector<std::string> const& left, std::vector<std::string> const& right,
        uint32_t consumers, uint32_t parsers, uint32_t chunk_size) {
    auto t0 = std::chrono::steady_clock::now();
    fastx_parser::FastxParser<T> parser =
        right.empty() ? fastx_parser::FastxParser<T>(left, consumers, parsers, chunk_size)
                      : fastx_parser::FastxParser<T>(left, right, consumers, parsers, chunk_size);
    parser.start();

    std::vector<stats> per_thread(consumers);
    std::vector<std::thread> threads;
    for (uint32_t t = 0; t != consumers; ++t) {
        threads.emplace_back([&parser, &per_thread, t] {
            stats s;
            auto rg = parser.getReadGroup();
            while (parser.refill(rg)) {
                for (auto const& record : rg) consume(record, s);
            }
            per_thread[t] = s;
        });
    }
    for (auto& t : threads) t.join();
    parser.stop();
    auto t1 = std::chrono::steady_clock::now();

    stats s;
    for (auto const& p : per_thread) {
        s.records += p.records;
        s.seq_bytes += p.seq_bytes;
        s.name_bytes += p.name_bytes;
        s.qual_bytes += p.qual_bytes;
        s.checksum += p.checksum;
    }
    double secs = std::chrono::duration<double>(t1 - t0).count();
    std::printf("records=%" PRIu64 " name_bytes=%" PRIu64 " seq_bytes=%" PRIu64
                " qual_bytes=%" PRIu64 " checksum=%016" PRIx64 "\n",
                s.records, s.name_bytes, s.seq_bytes, s.qual_bytes, s.checksum);
    std::fprintf(stderr, "%.3f s, %.2f M records/s, %.1f MB/s of sequence\n", secs,
                 s.records / secs / 1e6, s.seq_bytes / secs / 1e6);
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    std::vector<std::string> left, right;
    uint32_t consumers = 1, parsers = 1, chunk_size = 1000;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-t" && i + 1 < argc) {
            consumers = std::atoi(argv[++i]);
        } else if (a == "-p" && i + 1 < argc) {
            parsers = std::atoi(argv[++i]);
        } else if (a == "-c" && i + 1 < argc) {
            chunk_size = std::atoi(argv[++i]);
        } else if (a == "-2" && i + 1 < argc) {
            right.push_back(argv[++i]);
        } else if (a == "-n") {
            count_only = true;
        } else if (a == "-h" || a == "--help") {
            std::fprintf(stderr,
                         "usage: %s [-t consumers] [-p parsers] [-c chunk_size] "
                         "[-2 right.fq ...] file [file ...]\n",
                         argv[0]);
            return 0;
        } else {
            left.push_back(a);
        }
    }
    if (left.empty()) {
        std::fprintf(stderr, "no input files (try --help)\n");
        return 1;
    }
    try {
        if (right.empty()) {
            return run<fastx_parser::ReadSeq>(left, right, consumers, parsers, chunk_size);
        }
        return run<fastx_parser::ReadPair>(left, right, consumers, parsers, chunk_size);
    } catch (std::exception const& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 2;
    }
}
