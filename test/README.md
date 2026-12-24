# Tests and benchmark

`bench.cpp` (built as `build/bench` when this repo is the top-level CMake
project) parses the given files and prints record counts, byte counts and an
order-independent checksum, plus timing on stderr:

```bash
./build/bench [-t consumers] [-p parsers] [-c chunk_size] [-n] [-2 right.fq ...] file [file ...]
```

`-n` skips the per-record checksum, to measure pure feeding speed. The same
source also compiles against FQFeeder (it uses the FQFeeder spellings of the
API), which is how the two libraries are compared, both for speed and for
byte-identical output.

## Correctness tests

`gen.py` generates synthetic FASTA/FASTQ files *and* independently computes,
in pure Python, the exact stats line `bench` must print for them. This gives
a ground truth the parser cannot share bugs with, and lets the suite cover
corner cases no real file exercises: multi-member gzip, CRLF line endings,
missing final newline, wrapped FASTA, empty files, long reads, paired-end,
and inputs that must be *rejected* (multi-line FASTQ, truncated gzip).

```bash
python3 test/run_tests.py build/bench
```

## Real dataset

Synthetic reads are a poor benchmark: random sequence compresses much less
than real reads, which skews gzip decompression speed. For benchmarking and
as an end-to-end sanity check, use a real FASTQ: the first million reads of
run SRR801268 (the *S. enterica* query reads of Fulgor's benchmarks, 48 MiB),
from the
[Fulgor benchmark collections on Zenodo](https://zenodo.org/records/25414978):

```bash
wget https://zenodo.org/records/25414978/files/SRR801268_1.1M.fastq.gz
```

```bash
md5sum -c <<< "d0cc5a7434c53b477f5fceb5ffa7378d  SRR801268_1.1M.fastq.gz"
```

Passing it as a second argument adds real-data tests to the suite (stats must
be identical for any number of consumer threads and any chunk size, and
consistent in paired-end mode):

```bash
python3 test/run_tests.py build/bench SRR801268_1.1M.fastq.gz
```

## Benchmarking

At 48 MiB the file is parsed in a fraction of a second, too little to
exercise multithreading. Concatenated gzip files are themselves valid
(multi-member) gzip, so an arbitrarily large *real* input costs one `cat`
and no extra download:

```bash
for i in $(seq 20); do cat SRR801268_1.1M.fastq.gz; done > SRR801268_20x.fastq.gz
```

```bash
./build/bench -t 4 SRR801268_20x.fastq.gz
```

CI runs all of the above (with a 10x concatenation for the benchmark), and
caches the Zenodo download across runs.
