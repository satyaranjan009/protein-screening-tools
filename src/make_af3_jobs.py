#!/usr/bin/env python3
"""Generate AlphaFold Server job files for the folding campaign.

Reads a components CSV and writes one JSON job per requested prediction:
every single chain, plus the pairs and higher-order complexes listed in a
complexes file. Keeping the campaign in a file rather than in the browser is
what makes it reproducible and easy to extend.

components.csv columns
----------------------
    id,uniprot,sequence,note

complexes.txt
-------------
One complex per line, components separated by '+', optional stoichiometry with
'*', '#' for comments:

    CsgA+CsgC
    CsgA+CsgE
    CsgG*9+CsgF
    # CsgB+CsgA   not run yet

Usage
-----
    python make_af3_jobs.py --components components.csv \\
                            --complexes complexes.txt \\
                            --out af3_jobs/
"""

import argparse
import csv
import json
import os
import sys

# The server accepts a list of jobs per upload; keep batches small enough to
# resubmit cheaply if one job fails validation.
BATCH = 20


def load_components(path):
    comps = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            cid = (row.get("id") or "").strip()
            seq = "".join((row.get("sequence") or "").split()).upper()
            if not cid:
                continue
            if not seq:
                print(f"  ! {cid}: no sequence, skipped", file=sys.stderr)
                continue
            comps[cid] = seq
    return comps


def load_complexes(path):
    out = []
    if not path:
        return out
    with open(path) as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if line:
                out.append(line)
    return out


def parse_spec(spec):
    """'CsgG*9+CsgF' -> [('CsgG', 9), ('CsgF', 1)]"""
    parts = []
    for token in spec.split("+"):
        token = token.strip()
        if not token:
            continue
        if "*" in token:
            name, _, count = token.partition("*")
            parts.append((name.strip(), int(count)))
        else:
            parts.append((token, 1))
    return parts


def job(name, chains):
    return {
        "name": name,
        "modelSeeds": [],
        "sequences": [
            {"proteinChain": {"sequence": seq, "count": count}}
            for seq, count in chains
        ],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--components", required=True)
    ap.add_argument("--complexes", default=None)
    ap.add_argument("--out", required=True, help="output directory for JSON batches")
    ap.add_argument("--no-monomers", action="store_true",
                    help="skip the single-chain predictions")
    args = ap.parse_args()

    comps = load_components(args.components)
    if not comps:
        sys.exit("no components with sequences found")

    jobs = []
    if not args.no_monomers:
        for cid, seq in comps.items():
            jobs.append(job(cid, [(seq, 1)]))

    for spec in load_complexes(args.complexes):
        parts = parse_spec(spec)
        missing = [n for n, _ in parts if n not in comps]
        if missing:
            print(f"  ! {spec}: unknown component(s) {missing}, skipped", file=sys.stderr)
            continue
        name = "_".join(f"{n}x{c}" if c > 1 else n for n, c in parts)
        jobs.append(job(name, [(comps[n], c) for n, c in parts]))

    if not jobs:
        sys.exit("nothing to write")

    os.makedirs(args.out, exist_ok=True)
    written = []
    for i in range(0, len(jobs), BATCH):
        batch = jobs[i:i + BATCH]
        path = os.path.join(args.out, f"af3_batch_{i // BATCH + 1:02d}.json")
        with open(path, "w") as fh:
            json.dump(batch, fh, indent=2)
        written.append((path, len(batch)))

    for path, n in written:
        print(f"wrote {path}  ({n} job{'s' if n != 1 else ''})")
    print(f"\n{len(jobs)} prediction(s) in {len(written)} batch file(s).")
    print("Upload each batch at https://alphafoldserver.com and save the results "
          "into structures/ keeping the job name as the folder name.")


if __name__ == "__main__":
    main()
