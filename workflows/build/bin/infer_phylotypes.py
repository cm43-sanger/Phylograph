#!/usr/bin/env python

"""
Uses code reproduced from sourmash, with the following license:

=======
License
=======

Files: *
Copyright: 2016, The Regents of the University of California.
License: BSD-3-Clause
Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

    * Redistributions of source code must retain the above copyright
    notice, this list of conditions and the following disclaimer.

    * Redistributions in binary form must reproduce the above
    copyright notice, this list of conditions and the following
    disclaimer in the documentation and/or other materials provided
    with the distribution.

    * Neither the name of The Regents of the University of
    California, nor the names of contributors may be used to
    endorse or promote products derived from this software without
    specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""

import argparse
import csv
import hashlib
import gzip
import json
import os
import subprocess
import typing
import h5py
import numba
import numpy as np
from collections import defaultdict
from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from sklearn.cluster import DBSCAN
from tempfile import TemporaryDirectory

Sketch: typing.TypeAlias = np.ndarray[tuple[int], np.dtype[np.uint64]]

TOTAL_CPUS = os.cpu_count() or 1


def md5sum(k: int, mins: Iterable[int]):
    ctx = hashlib.md5()
    ctx.update(str(k).encode())
    for min_ in mins:
        ctx.update(str(min_).encode())
    return ctx.hexdigest()


def open_file(filename: str, write: bool):
    mode = "wt" if write else "rt"
    if filename.endswith(".gz"):
        return gzip.open(filename, mode)
    return open(filename, mode)


@contextmanager
def signature_writer(filename: str):
    num = 0
    with open_file(filename, write=True) as handle:

        def _write(collection: dict):
            nonlocal num
            if num:
                handle.write(",")
            json.dump(collection, handle)
            num += 1

        handle.write("[")
        yield _write
        handle.write("]")


def load_basename_lookup(stats_path: str):
    with open_file(stats_path, write=False) as handle:
        rows: list[tuple[int, str, str]] = [
            (int(row["N50"]), row["name"], row["file"])
            for row in csv.DictReader(handle)
        ]
    rows.sort(key=lambda row: row[0], reverse=True)
    return {
        os.path.basename(file): (i, name, file)
        for i, (n50, name, file) in enumerate(rows)
    }


def unpack_manysketches(
    manysketch_paths: list[str],
    merged_path: str,
    basename_lookup: dict[str, tuple[int, str, str]],
    num_threads: int | None,
):
    def worker(manysketch_path: str):
        result: list[tuple[int, str, str, dict]] = []
        with TemporaryDirectory() as work_dir:
            subprocess.run(["unzip", "-q", manysketch_path, "-d", work_dir], check=True)
            manifest_path = os.path.join(work_dir, "SOURMASH-MANIFEST.csv")
            with open(manifest_path) as manifest_handle:
                lines = (line for line in manifest_handle if not line.startswith("#"))
                for row in csv.DictReader(lines):
                    basename = row["name"]
                    i, name, file = basename_lookup[basename]
                    sig_path = os.path.join(work_dir, row["internal_location"])
                    with gzip.open(sig_path, "rt") as sig_handle:
                        (collection,) = json.load(sig_handle)
                    collection["name"] = name
                    collection["filename"] = file
                    result.append((i, name, basename, collection))
        return result

    collection = None
    rows: list[tuple[int, str, str, Sketch]] = []
    with (
        ThreadPoolExecutor(num_threads) as pool,
        signature_writer(merged_path) as write_signature,
    ):
        for result in pool.map(worker, manysketch_paths):
            for i, name, basename, collection in result:
                write_signature(collection)
                (signature,) = collection["signatures"]
                sketch = np.array(signature.pop("mins"), dtype=np.uint64)
                rows.append((i, name, basename, sketch))
    assert collection is not None, "no sketches"
    collection.pop("filename")
    rows.sort(key=lambda row: row[0])
    # zip would be nicer here but numba needs lists not tuples
    names: list[str] = []
    basenames: list[str] = []
    sketches: list[Sketch] = []
    for i, name, basename, sketch in rows:
        names.append(name)
        basenames.append(basename)
        sketches.append(sketch)
    return (names, basenames, sketches, collection)


@numba.njit
def get_intersection(a: Sketch, b: Sketch):
    i = j = count = 0
    while i < a.size and j < b.size:
        a_: int = a[i]
        b_: int = b[j]
        equal = a_ == b_
        i += equal or a_ < b_
        j += equal or b_ < a_
        count += equal
    return count


@numba.njit
def get_rep_distance(intersection: int, query: Sketch, k: int):
    containment = intersection / query.size
    containment_ani: float = containment ** (1.0 / k)
    return 1.0 - containment_ani


@numba.njit
def get_hierarchy(sketches: list[Sketch], k: int, rep_threshold: float):
    num = len(sketches)
    num_core = num
    reps = np.arange(num, dtype=np.uint32)
    rep_distances = np.zeros(num, dtype=np.float64)
    sparse_core_distances: list[tuple[int, int, float]] = []
    for i in range(num - 1):
        if reps[i] != i:
            continue
        reference = sketches[i]
        for j in range(i + 1, num):
            if reps[j] != j:
                continue
            query = sketches[j]
            intersection = get_intersection(reference, query)
            rep_distance = get_rep_distance(intersection, query, k)
            if rep_distance < rep_threshold:
                num_core -= 1
                reps[j] = i
                rep_distances[j] = rep_distance
                continue
            core_distance = 0.5 * (
                rep_distance + get_rep_distance(intersection, reference, k)
            )
            sparse_core_distances.append((i, j, core_distance))
    upper_core_distances = np.empty(num_core * (num_core - 1) // 2, dtype=np.float64)
    p = 0
    for i, j, core_distance in sparse_core_distances:
        if reps[i] != i or reps[j] != j:
            continue
        upper_core_distances[p] = core_distance
        p += 1
    return (num_core, reps, upper_core_distances, rep_distances)


def load_hierarchy(filename: str):
    with h5py.File(filename) as handle:

        def load_dataset(name: str):
            dataset = handle[name]
            assert isinstance(dataset, h5py.Dataset)
            return dataset

        names = load_dataset("names").asstr()[:]
        reps = load_dataset("reps")[:]
        num_core = load_dataset("num_core")[()]
        compressed_core_distances = load_dataset("core_distances")[:]
    core_distances = np.empty([num_core, num_core], dtype=np.float64)
    np.fill_diagonal(core_distances, 0.0)
    start = 0
    for row in range(num_core):
        stop = start + row
        core_distances[row, :row] = core_distances[:row, row] = (
            compressed_core_distances[start:stop]
        )
        start = stop
    return (names, reps, core_distances)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--in_stats", required=True)
    parser.add_argument("--out_hierarchy", required=True)
    parser.add_argument("--out_sketches", required=True)
    parser.add_argument("--out_phylotypes", required=True)
    parser.add_argument("--out_manifest_dir", required=True)
    parser.add_argument("--rep_threshold", required=True, type=float)
    parser.add_argument("--eps", type=float, required=True)
    parser.add_argument("--min_samples", type=int, required=True)
    parser.add_argument("--compression", type=int, choices=range(10), default=4)
    parser.add_argument("--threads", default=-1, type=int)
    parser.add_argument("in_manysketches", nargs="+")
    args = parser.parse_args()

    num_threads = TOTAL_CPUS if args.threads < 1 else args.threads

    os.makedirs(args.out_manifest_dir, exist_ok=True)

    basename_lookup = load_basename_lookup(args.in_stats)

    names, basenames, sketches, collection = unpack_manysketches(
        args.in_manysketches,
        args.out_sketches,
        basename_lookup,
        num_threads=num_threads,
    )
    signature = collection["signatures"][0]
    k = signature["ksize"]

    num_core, reps, upper_core_distances, rep_distances = get_hierarchy(
        sketches, k, args.rep_threshold
    )

    core_distances = np.empty_like(upper_core_distances, shape=[num_core, num_core])
    np.fill_diagonal(core_distances, 0.0)
    start = 0
    for row in range(num_core - 1):
        stop = start + (num_core - row - 1)
        chunk = upper_core_distances[start:stop]
        core_distances[row, row + 1 :] = chunk
        core_distances[row + 1 :, row] = chunk
        start = stop

    _cores, core_inverse, core_counts = np.unique(
        reps, return_inverse=True, return_counts=True, sorted=True
    )

    model = DBSCAN(
        eps=args.eps,
        min_samples=args.min_samples,
        metric="precomputed",
        n_jobs=num_threads,
    )

    core_phylotypes = model.fit_predict(core_distances, sample_weight=core_counts)
    core_phylotypes += 1  # un/clustered go from -1/0+ to 0/1+

    with h5py.File(args.out_hierarchy, "w") as hierarchy_handle:
        for name, dtype, data in (
            ("names", h5py.string_dtype("utf-8"), names),
            ("reps", np.uint32, reps),
            ("rep_distances", np.float32, rep_distances),
            ("core_phylotypes", np.uint32, core_phylotypes),
            ("upper_core_distances", np.float32, upper_core_distances),
        ):
            hierarchy_handle.create_dataset(
                name, dtype=dtype, data=data, compression=args.compression
            )

    phylotype_data = defaultdict(list)
    with open_file(args.out_phylotypes, write=True) as handle:
        print("name", "rep", "phylotype", sep=",", file=handle)
        for i, (name, basename, rep, core_index, sketch) in enumerate(
            zip(names, basenames, reps, core_inverse, sketches)
        ):
            phylotype = core_phylotypes[core_index]
            if phylotype != 0:
                is_core = i == rep
                phylotype_data[phylotype].append((name, basename, is_core, sketch))
            print(
                name,
                names[rep],
                phylotype if phylotype else "",
                sep=",",
                file=handle,
            )

    for phylotype, data in phylotype_data.items():
        manifest_path = os.path.join(args.out_manifest_dir, f"{phylotype}.tsv")
        with open(manifest_path, "w") as manifest_handle:
            for name, basename, is_core, sketch in data:
                print(name, basename, int(is_core), sep="\t", file=manifest_handle)


if __name__ == "__main__":
    main()
