#!/usr/bin/env python3

import argparse
import gzip
import os

import pandas as pd


def open_file(filename: str, write: bool):
    mode = "wt" if write else "rt"
    if filename.endswith(".gz"):
        return gzip.open(filename, mode)
    return open(filename, mode)


def load_stats(filename: str):
    with open_file(filename, write=False) as handle:
        stats = pd.read_csv(handle, sep="\t", index_col="file")
    stats.index = stats.index.map(os.path.basename)
    return stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--in_manifest", required=True)
    parser.add_argument("--out_stats", required=True)
    parser.add_argument("--out_summary", required=True)
    parser.add_argument("--source", choices=["seqkit"])
    parser.add_argument("--method", action="append", required=True)
    parser.add_argument("in_stats", nargs="+")
    args = parser.parse_args()

    stats = pd.concat(map(load_stats, args.in_stats))

    summary = pd.DataFrame(
        {method: getattr(stats, method)(numeric_only=True) for method in args.method}
    ).T
    with open_file(args.out_summary, write=True) as handle:
        summary.to_csv(handle, header=True, index_label="method")

    with open_file(args.in_manifest, write=False) as manifest_handle:
        manifest = pd.read_csv(manifest_handle)
    manifest.index = manifest["file"].map(os.path.basename)

    merged = manifest.join(stats)
    with open_file(args.out_stats, write=True) as handle:
        merged.to_csv(handle, header=True, index=False)


if __name__ == "__main__":
    main()
