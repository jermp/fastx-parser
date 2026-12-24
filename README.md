# fastx-parser

A small and fast FASTA/FASTQ chunk feeder for multi-threaded consumers,
**API-compatible with [FQFeeder](https://github.com/rob-p/FQFeeder)** — a
drop-in replacement, in one header of ~700 lines.

### Why

In a `FastxParser`-style pipeline a single producer thread feeds record
chunks to many consumer threads, so the producer's speed caps the whole
program. FQFeeder's producer does *everything* serially: it decompresses with
zlib's `gzread` and parses every record with kseq. fastx-parser restructures the work
so that the producer does the least possible per byte, and uses a much faster
decompressor:

- **ISA-L.** Gzip input is decompressed with
  [ISA-L](https://github.com/intel/isa-l)'s `isal_inflate`, typically 2-3x
  faster than zlib (zlib remains as a build-time fallback). Multi-member
  files (bgzip, concatenated gzip) and plain uncompressed files are handled
  transparently, whatever the file extension.
- **The producer never looks at records.** It only cuts the decompressed
  stream into chunks at record boundaries, by counting newlines with
  `memchr` (4 lines per FASTQ record; a line starting with `>` opens a FASTA
  record). Record splitting and field copying happen in `refill()`, i.e. in
  the consumer threads, in parallel.
- **Nothing is allocated in steady state.** Chunks, record vectors and their
  strings are recycled through the free-chunk queue, so after warm-up no
  memory is allocated or freed. Queues are plain mutex + condition variable:
  at chunk granularity (1000 reads) their cost is unmeasurable, and idle
  threads sleep instead of spinning.

### Performance

20M real reads — the first 10^6 reads of run SRR801268 (see
[test/README.md](test/README.md)) concatenated 20 times, i.e. 2.1 GB of
FASTQ in 1.0 GB of (multi-member) gzip — on a 4-core Linux container, with
`t` consumer threads computing a per-record checksum and one producer. Both
tools produce byte-identical records.

| `.fq.gz`  | FQFeeder (zlib + kseq) | fastx-parser (ISA-L)   | speedup  |
|-----------|------------------------|------------------------|----------|
| t=1       | 20.9 s (0.96 M reads/s) | 9.0 s (2.21 M reads/s) | **2.3x** |
| t=4       | 19.3 s (1.03 M reads/s) | 5.9 s (3.40 M reads/s) | **3.3x** |

FQFeeder is flat in the number of threads, because its lone producer parses
every record itself; fastx-parser scales, because consumers do the parsing,
until the producer is left doing only decompression — the serial part of the
problem — at ISA-L speed (~2.5x zlib's). Built with the zlib fallback
(`-DFASTX_PARSER_WITH_ISAL=OFF`), fastx-parser matches FQFeeder at t=1: on
compressed input the single-thread gain comes from ISA-L, while the design
is what makes the extra threads count (and gives ~1.2x on plain,
uncompressed files, where there is nothing to decompress).

### Build

fastx-parser is a header-only C++17 library; the only build choice is the gzip back
end. Install ISA-L (`libisal-dev` on Debian/Ubuntu, `isa-l` on conda-forge
and Homebrew); if CMake does not find it (hint: `-DISAL_ROOT=<prefix>`), it
falls back to zlib with a warning.

With CMake, either `add_subdirectory(fastx-parser)` (e.g. as a git submodule) or
`FetchContent`, then

```cmake
target_link_libraries(your_target PRIVATE fastx_parser::fastx_parser)
```

To build the bench/test driver and run the tests:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

### Usage

```cpp
#include "fastx_parser.hpp"

std::vector<std::string> files = {"reads.fq.gz"};
fastx_parser::parser<fastx_parser::read_seq> p(files, num_consumers, num_producers);
p.start();

// in each of the num_consumers threads:
auto rg = p.get_read_group();
while (p.refill(rg)) {
    uint64_t first_read_id = rg.chunk_frag_offset().frag_idx;
    for (auto const& record : rg) {
        // record.name, record.comment, record.seq, record.qual are std::string
    }
}

p.stop();  // throws if any producer hit an error
```

For paired-end files use `fastx_parser::parser<fastx_parser::read_pair>`
with two file lists; records then have `.first` and `.second`. One producer
thread fully saturates one gzip stream, so `num_producers` beyond the number
of files (pairs) is clamped.

A small alias block at the end of the header also provides the FQFeeder
spellings (`FastxParser`, `ReadSeq`, `getReadGroup()`, ...), so code written
for FQFeeder compiles unchanged.

### Behavior notes

- FASTQ records must be the standard four lines. A multi-line FASTQ record
  raises an error instead of being misparsed. Multi-line FASTA is fully
  supported, as are CRLF line endings and a missing final newline.
- Chunks hold up to `chunk_size` records (default 1000, as in FQFeeder) but
  are also cut at ~4 MB so that long-read inputs do not inflate memory use.
- Invalid input (truncated gzip, malformed records, `seq`/`qual` length
  mismatch) raises `std::range_error`, either from `stop()` (producer-side
  errors, as in FQFeeder) or from `refill()` (record-level errors).

### License

MIT. The API design follows Rob Patro's FQFeeder (BSD-3); the
implementation is new. The ISA-L reading loop follows the approach of
[tuna](https://github.com/vicLeva/tuna)'s `GzReader`.
