#!/usr/bin/env python3

import argparse
import gzip
import os
import sys


def open_binary_maybe_gzipped(filename: str):
    if filename.endswith(".gz"):
        return gzip.open(filename, "rb")
    return open(filename, "rb")


def split_record(name: str, recno: int, seq: bytearray, min_len: int, kmer_length: int):
    if not seq:
        raise RuntimeError(f"Empty sequence in {name}")
    length = len(seq)
    overlap = kmer_length - 1
    num = max(1, (length - overlap) // (min_len - overlap))
    total_length = length + overlap * (num - 1)
    length_short = total_length // num
    length_long = length_short + 1
    num_long = total_length % num
    output = sys.stdout.buffer
    start = 0
    for i in range(num):
        length_ = length_long if i < num_long else length_short
        stop = start + length_
        output.write(f">{name}_{recno + i}\n".encode())
        output.write(seq[start:stop])
        output.write(b"\n")
        start = stop - overlap
    if start != length - overlap:
        raise RuntimeError("Didn't reach end")
    return recno + num


def split_fasta(name: str, filename: str, min_len: int, kmer_length: int):
    with open_binary_maybe_gzipped(filename) as f:
        lines = (line.rstrip(b"\r\n") for line in f)
        line = next(lines, None)
        if line is None:
            return
        if not line.startswith(b">"):
            raise RuntimeError("FASTA must start with >")
        recno = 1
        seq = bytearray()
        for line in lines:
            if not line.startswith(b">"):
                seq.extend(line)
                continue
            recno = split_record(name, recno, seq, min_len, kmer_length)
            seq.clear()  # Empty seq for the next record (Python also frees its buffer here, which is unexpected and unwanted)
        split_record(name, recno, seq, min_len, kmer_length)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--manifest",
        required=True,
        help="TSV manifest of name/basename pairs (assemblies may be gzipped)",
    )
    parser.add_argument(
        "--asm_dir", required=True, help="Directory in which assemblies are stored"
    )
    parser.add_argument(
        "--min_len", type=int, required=True, help="Minimum length of each chunk"
    )
    parser.add_argument(
        "--kmer_length",
        type=int,
        required=True,
        help="Kmer length (chunks overlap by k-1)",
    )
    args = parser.parse_args()
    if args.min_len < 1:
        parser.error("min_len must be positive")
    if args.kmer_length < 1 or args.kmer_length > args.min_len:
        parser.error("kmer_length must be in range [1, min_len]")

    with open(args.manifest) as f:
        for lineno, line in enumerate(f, start=1):
            try:
                name, basename, *_ = line.rstrip("\r\n").split("\t")
            except ValueError:
                raise ValueError(f"Invalid TSV line {lineno}")
            filename = os.path.join(args.asm_dir, basename)
            split_fasta(name, filename, args.min_len, args.kmer_length)


if __name__ == "__main__":
    main()
