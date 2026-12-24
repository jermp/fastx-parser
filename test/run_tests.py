#!/usr/bin/env python3
"""Run the bench binary over generated inputs and compare its stats line with
the one test/gen.py predicts; see test/README.md.

Usage: run_tests.py path/to/bench [real.fastq.gz]

With a second argument (a real FASTQ, e.g. SRR801268_1.1M.fastq.gz, see
test/README.md), also checks the parser on it: identical stats whatever the
number of consumer threads and the chunk size, and consistent paired-end
stats when the file is paired with a copy of itself.
"""
import shutil, subprocess, sys, tempfile, os

HERE = os.path.dirname(os.path.abspath(__file__))
GEN = os.path.join(HERE, "gen.py")
BENCH = sys.argv[1] if len(sys.argv) > 1 else "./bench"

CASES = [
    ("fastq plain", ["-n", "5000", "--len", "120", "--comments"], []),
    ("fastq gzip", ["-n", "5000", "--gzip"], []),
    ("fastq gzip multi-member", ["-n", "5000", "--gzip", "--members", "7"], []),
    ("fastq crlf, no final newline", ["-n", "500", "--crlf", "--no-final-newline"], []),
    ("fastq long reads", ["-n", "200", "--len", "20000", "--gzip"], []),
    ("fasta single-line", ["-n", "3000", "--fasta", "--comments"], []),
    ("fasta multi-line gzip", ["-n", "3000", "--fasta", "--wrap", "60", "--gzip"], []),
    ("fasta crlf wrapped, no final newline",
     ["-n", "300", "--fasta", "--wrap", "50", "--crlf", "--no-final-newline"], []),
    ("fastq one record", ["-n", "1"], []),
    ("fastq empty", ["-n", "0"], []),
]


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(map(str, cmd))} failed:\n{r.stdout}{r.stderr}")
    return r.stdout.strip().splitlines()[-1] if r.stdout.strip() else ""


def main():
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, (label, genargs, benchargs) in enumerate(CASES):
            path = os.path.join(tmp, f"case{i}")
            expected = run([sys.executable, GEN, path] + genargs)
            for threads in ("1", "4"):
                got = run([BENCH, "-t", threads, "-c", "128"] + benchargs + [path])
                ok = got == expected
                failures += not ok
                print(f"[{'ok' if ok else 'FAIL'}] {label} (t={threads})")
                if not ok:
                    print(f"  expected: {expected}\n  got:      {got}")

        # multiple files in one parser, several parser threads
        p1, p2 = os.path.join(tmp, "m1"), os.path.join(tmp, "m2")
        e1 = run([sys.executable, GEN, p1, "-n", "2000", "--gzip", "--seed", "1"])
        e2 = run([sys.executable, GEN, p2, "-n", "3000", "--gzip", "--seed", "2"])

        def stats(line):
            return {k: v for k, v in (f.split("=") for f in line.split())}

        s1, s2 = stats(e1), stats(e2)
        want = {k: int(s1[k]) + int(s2[k]) for k in s1 if k != "checksum"}
        want["checksum"] = (int(s1["checksum"], 16) + int(s2["checksum"], 16)) & ((1 << 64) - 1)
        got = stats(run([BENCH, "-t", "4", "-p", "2", p1, p2]))
        ok = (int(got["records"]) == want["records"]
              and int(got["seq_bytes"]) == want["seq_bytes"]
              and int(got["checksum"], 16) == want["checksum"])
        failures += not ok
        print(f"[{'ok' if ok else 'FAIL'}] two files, two parser threads")

        # paired-end
        l, r = os.path.join(tmp, "left.fq.gz"), os.path.join(tmp, "right.fq.gz")
        run([sys.executable, GEN, l, "-n", "4000", "--gzip", "--seed", "7"])
        expected = run([sys.executable, GEN, r, "-n", "4000", "--gzip", "--seed", "8",
                        "--pair-of", "7"])
        got = run([BENCH, "-t", "4", "-2", r, l])
        ok = got == expected
        failures += not ok
        print(f"[{'ok' if ok else 'FAIL'}] paired-end fastq.gz")
        if not ok:
            print(f"  expected: {expected}\n  got:      {got}")

        # malformed input must raise, not misparse: multi-line FASTQ
        bad = os.path.join(tmp, "bad.fq")
        with open(bad, "w") as f:
            f.write("@r1\nACGT\nACGT\n+\nIIIIIIII\n")
        r = subprocess.run([BENCH, bad], capture_output=True, text=True)
        ok = r.returncode != 0
        failures += not ok
        print(f"[{'ok' if ok else 'FAIL'}] multi-line fastq rejected")

        # truncated gzip must raise
        trunc = os.path.join(tmp, "trunc.fq.gz")
        run([sys.executable, GEN, trunc, "-n", "2000", "--gzip"])
        with open(trunc, "r+b") as f:
            f.truncate(os.path.getsize(trunc) // 2)
        r = subprocess.run([BENCH, trunc], capture_output=True, text=True)
        ok = r.returncode != 0
        failures += not ok
        print(f"[{'ok' if ok else 'FAIL'}] truncated gzip rejected")

        if len(sys.argv) > 2:
            failures += real_file_tests(sys.argv[2], tmp)

    print("all tests passed" if failures == 0 else f"{failures} test(s) FAILED")
    return 1 if failures else 0


def real_file_tests(real, tmp):
    failures = 0
    ref = run([BENCH, "-t", "1", real])
    for extra in (["-t", "4"], ["-t", "4", "-c", "37"], ["-t", "2", "-c", "100000"]):
        got = run([BENCH] + extra + [real])
        ok = got == ref
        failures += not ok
        print(f"[{'ok' if ok else 'FAIL'}] real file, {' '.join(extra)}")
        if not ok:
            print(f"  expected: {ref}\n  got:      {got}")

    # paired with a copy of itself: same records, doubled byte counts
    copy = os.path.join(tmp, "copy_" + os.path.basename(real))
    shutil.copy(real, copy)
    s, p = (dict(f.split("=") for f in line.split())
            for line in (ref, run([BENCH, "-t", "4", "-2", copy, real])))
    ok = (p["records"] == s["records"]
          and int(p["seq_bytes"]) == 2 * int(s["seq_bytes"])
          and int(p["qual_bytes"]) == 2 * int(s["qual_bytes"]))
    failures += not ok
    print(f"[{'ok' if ok else 'FAIL'}] real file, paired with itself")
    return failures


if __name__ == "__main__":
    sys.exit(main())
