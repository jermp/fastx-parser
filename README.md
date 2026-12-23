# fastx-parser

A small and fast FASTA/FASTQ chunk feeder for multi-threaded consumers,
**API-compatible with [FQFeeder](https://github.com/rob-p/FQFeeder)** — a
drop-in replacement, in one header of ~600 lines.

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

8M synthetic reads of ~150 bp (2.6 GB FASTQ, 1.35 GB gzipped), 4-core Linux
container, consumer threads computing a per-record checksum; `t` consumer
threads, one producer. Both tools produce byte-identical records.

| input     | FQFeeder (zlib + kseq) | fastx-parser (ISA-L)          | speedup |
|-----------|------------------------|-----------------------|---------|
| `.fq.gz`, t=1 | 13.2 s (0.61 M reads/s) | 5.0 s (1.61 M reads/s) | **2.7x** |
| `.fq.gz`, t=4 | 13.7 s (0.59 M reads/s) | 6.0 s (1.34 M reads/s) | **2.3x** |
| plain `.fq`, t=4 | 1.6 s (4.9 M reads/s) | 1.4 s (5.6 M reads/s) | 1.2x |

On gzipped input both pipelines are bound by the serial decompressor, so the
feed rate *is* the decompression rate: ~520 MB/s (ISA-L) vs. ~200 MB/s
(zlib) of decompressed bytes here. Built with the zlib fallback
(`-DFASTX_PARSER_WITH_ISAL=OFF`), fastx-parser matches FQFeeder (12.6 s vs. 13.2 s): the
speedup on compressed input comes from ISA-L, the design keeps everything
else off the critical path.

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

The API is FQFeeder's:

```cpp
#include "fastx_parser.hpp"

std::vector<std::string> files = {"reads.fq.gz"};
fastx_parser::FastxParser<fastx_parser::ReadSeq> parser(files, num_consumers, num_producers);
parser.start();

// in each of the num_consumers threads:
auto rg = parser.getReadGroup();
while (parser.refill(rg)) {
    uint64_t first_read_id = rg.chunk_frag_offset().frag_idx;
    for (auto const& record : rg) {
        // record.name, record.comment, record.seq, record.qual are std::string
    }
}

parser.stop();  // throws if any producer hit an error
```

For paired-end files use `fastx_parser::FastxParser<fastx_parser::ReadPair>`
with two file lists; records then have `.first` and `.second`. One producer
thread fully saturates one gzip stream, so `num_producers` beyond the number
of files (pairs) is clamped.

### Behavior notes

- FASTQ records must be the standard four lines. A multi-line FASTQ record
  raises an error instead of being misparsed. Multi-line FASTA is fully
  supported, as are CRLF line endings and a missing final newline.
- Chunks hold up to `chunkSize` records (default 1000, as in FQFeeder) but
  are also cut at ~4 MB so that long-read inputs do not inflate memory use.
- Invalid input (truncated gzip, malformed records, `seq`/`qual` length
  mismatch) raises `std::range_error`, either from `stop()` (producer-side
  errors, as in FQFeeder) or from `refill()` (record-level errors).

### License

MIT. The API design follows Rob Patro's FQFeeder (BSD-3); the
implementation is new. The ISA-L reading loop follows the approach of
[tuna](https://github.com/vicLeva/tuna)'s `GzReader`.
