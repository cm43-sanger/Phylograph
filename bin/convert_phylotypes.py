#!/usr/bin/env python3

import argparse
import csv
import gzip
import os
import re
from collections import defaultdict

NON_WORD = re.compile(r"\W")


def open_file(filename: str, write: bool):
    mode = "wt" if write else "rt"
    if filename.endswith(".gz"):
        return gzip.open(filename, mode)
    return open(filename, mode)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--in_manifest", required=True)
    parser.add_argument("--in_phylotypes", required=True)
    parser.add_argument("--out_phylotypes", required=True)
    parser.add_argument("--out_manifest_dir", required=True)
    args = parser.parse_args()

    os.makedirs(args.out_manifest_dir, exist_ok=True)

    with open_file(args.in_manifest, write=False) as manifest_handle:
        basename_lookup = {
            row["name"]: os.path.basename(row["file"])
            for row in csv.DictReader(manifest_handle)
        }

    phylotypes: defaultdict[str, list[tuple[str, str, str]]] = defaultdict(list)
    with (
        open_file(args.in_phylotypes, write=False) as in_handle,
        open_file(args.out_phylotypes, write=True) as out_handle,
    ):
        print("name", "rep", "phylotype", sep=",", file=out_handle)
        for row in csv.DictReader(in_handle):
            phylotype = row["phylotype"]
            if NON_WORD.search(phylotype):
                raise ValueError(
                    f"Phylotype includes non-word characters: {phylotype!r}"
                )
            name = row["name"]
            if name not in basename_lookup:
                raise ValueError(f"Name not found in manifest: {name!r}")
            basename = basename_lookup[name]
            if not basename:
                raise ValueError(f"Duplicate name: {name!r}")
            rep = row.get("rep", name)
            basename_lookup[name] = ""
            phylotypes[phylotype].append((name, basename, rep))
            print(name, rep, phylotype, sep=",", file=out_handle)

    for name, basename in basename_lookup.items():
        if basename:
            raise ValueError(f"Name not found in phylotypes: {name!r}")

    for phylotype, data in phylotypes.items():
        manifest_path = os.path.join(args.out_manifest_dir, f"{phylotype}.tsv")
        with open(manifest_path, "wt") as manifest_handle:
            for name, basename, rep in data:
                is_core = rep == name
                print(name, basename, int(is_core), sep="\t", file=manifest_handle)


if __name__ == "__main__":
    main()
