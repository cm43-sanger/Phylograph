#!/usr/bin/env python3

import argparse
import csv


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gather", required=True)
    parser.add_argument("--target", required=True)
    args = parser.parse_args()

    target = ""
    best_ani = 0.0
    with open(args.gather) as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError("Missing header")
        elif "match_name" in reader.fieldnames:  # fastgather output
            match_name_col = "match_name"
        elif "name" in reader.fieldnames:  # gather output
            match_name_col = "name"
        else:
            raise ValueError("Neither name nor match_name column")
        for row in reader:
            ani = float(row["query_containment_ani"])
            if ani <= best_ani:
                continue
            target = row[match_name_col]
            best_ani = ani

    with open(args.target, "w") as handle:
        handle.write(target)


if __name__ == "__main__":
    main()
