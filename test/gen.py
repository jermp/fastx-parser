#!/usr/bin/env python3
"""Generate FASTA/FASTQ test files and print the stats line that src/bench.cpp
is expected to print for them (same FNV-1a based, order-independent checksum).
"""
import argparse, gzip, io, random, sys

FNV_OFF = 14695981039346656037
FNV_PRIME = 1099511628211
MASK = (1 << 64) - 1


def fnv1a(h, data):
    for b in data:
        h = ((h ^ b) * FNV_PRIME) & MASK
    return h


def hash_read(h, name, seq, qual):
    h = fnv1a(h, name)
    h = fnv1a(h, b"\x01")
    h = fnv1a(h, seq)
    h = fnv1a(h, b"\x02")
    h = fnv1a(h, qual)
    return h


def make_records(n, length, rng, comments):
    recs = []
    for i in range(n):
        name = f"read_{i}".encode()
        comment = f"meta={rng.randint(0, 999)} x:y:{i}".encode() if comments else b""
        ln = max(1, length + rng.randint(-length // 2, length // 2))
        seq = bytes(rng.choice(b"ACGTN") for _ in range(ln))
        qual = bytes(rng.randint(33, 73) for _ in range(ln))
        recs.append((name, comment, seq, qual))
    return recs


def serialize(recs, fastq, wrap, crlf, final_newline):
    eol = b"\r\n" if crlf else b"\n"
    out = io.BytesIO()
    for name, comment, seq, qual in recs:
        header = name + (b" " + comment if comment else b"")
        if fastq:
            out.write(b"@" + header + eol + seq + eol + b"+" + eol + qual + eol)
        else:
            out.write(b">" + header + eol)
            step = wrap if wrap else len(seq)
            for i in range(0, len(seq), step):
                out.write(seq[i : i + step] + eol)
    data = out.getvalue()
    if not final_newline:
        data = data.rstrip(b"\r\n")
    return data


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("-n", type=int, default=1000)
    ap.add_argument("--len", type=int, default=100, dest="length")
    ap.add_argument("--fasta", action="store_true")
    ap.add_argument("--wrap", type=int, default=0, help="FASTA line width (0: single line)")
    ap.add_argument("--gzip", action="store_true")
    ap.add_argument("--members", type=int, default=1, help="gzip members (bgzip-like)")
    ap.add_argument("--crlf", action="store_true")
    ap.add_argument("--no-final-newline", action="store_true")
    ap.add_argument("--comments", action="store_true")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--pair-of", default=None, help="stats are for pairs with this left file's seed")
    args = ap.parse_args()

    rng = random.Random(args.seed)
    recs = make_records(args.n, args.length, rng, args.comments)
    data = serialize(recs, not args.fasta, args.wrap, args.crlf, not args.no_final_newline)

    if args.gzip:
        blob = b""
        k = max(1, args.members)
        step = (len(data) + k - 1) // k
        for i in range(0, len(data), step):
            blob += gzip.compress(data[i : i + step])
        data = blob
    with open(args.out, "wb") as f:
        f.write(data)

    if args.pair_of is not None:
        left = random.Random(int(args.pair_of))
        lrecs = make_records(args.n, args.length, left, args.comments)
        checksum = name_b = seq_b = qual_b = 0
        for (ln_, lc, ls, lq), (rn, rc, rs, rq) in zip(lrecs, recs):
            if args.fasta:
                lq = rq = b""
            h = hash_read(FNV_OFF, ln_, ls, lq)
            h = fnv1a(h, b"\x03")
            h = hash_read(h, rn, rs, rq)
            checksum = (checksum + h) & MASK
            name_b += len(ln_) + len(rn)
            seq_b += len(ls) + len(rs)
            qual_b += len(lq) + len(rq)
        print(f"records={len(recs)} name_bytes={name_b} seq_bytes={seq_b} "
              f"qual_bytes={qual_b} checksum={checksum:016x}")
        return

    checksum = name_b = seq_b = qual_b = 0
    for name, comment, seq, qual in recs:
        q = b"" if args.fasta else qual
        checksum = (checksum + hash_read(FNV_OFF, name, seq, q)) & MASK
        name_b += len(name)
        seq_b += len(seq)
        qual_b += len(q)
    print(f"records={len(recs)} name_bytes={name_b} seq_bytes={seq_b} "
          f"qual_bytes={qual_b} checksum={checksum:016x}")


if __name__ == "__main__":
    main()
