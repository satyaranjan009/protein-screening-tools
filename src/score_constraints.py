#!/usr/bin/env python3
"""Per-position sequence constraint from a ProteinMPNN design ensemble.

Reads a ProteinMPNN FASTA, computes the Shannon entropy of the amino-acid
distribution at every position across the designs, converts it to a constraint
score in [0, 1] (1 = invariant, 0 = freely variable) and writes:

  * a CSV of per-position scores, and
  * a PyMOL script that puts the score in the B-factor column and applies the
    red-yellow-blue scale required by the task.

The first record of a ProteinMPNN FASTA is the input sequence; it is reported as
the native reference and excluded from the statistics.

Usage
-----
    python score_constraints.py --fasta designs.fa --chain A --out constraints.pml

Multi-chain designs: ProteinMPNN separates chains with '/'. Use --chain-index to
pick which chain to score (0-based, default 0) and --chain for the PyMOL chain id.
"""

import argparse
import csv
import math
import os
import sys
from collections import Counter

AA = "ACDEFGHIKLMNPQRSTVWY"
LOG20 = math.log(20)


def read_fasta(path):
    """Yield (header, sequence) pairs."""
    header, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            else:
                chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def split_chain(seq, index):
    parts = seq.split("/")
    if index >= len(parts):
        sys.exit(f"chain index {index} out of range: sequence has {len(parts)} chain(s)")
    return parts[index]


def entropy(column):
    """Shannon entropy of one column, in nats, over the 20 amino acids."""
    counts = Counter(c for c in column if c in AA)
    total = sum(counts.values())
    if total == 0:
        return float("nan")
    h = 0.0
    for n in counts.values():
        p = n / total
        h -= p * math.log(p)
    return h


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True,
                    help="ProteinMPNN output FASTA for the monomer IN COMPLEX")
    ap.add_argument("--baseline", default=None,
                    help="optional ProteinMPNN FASTA for the monomer ALONE. When given, "
                         "the reported score is the drop in entropy caused by the "
                         "partner, which isolates interface constraint from fold "
                         "constraint.")
    ap.add_argument("--baseline-chain-index", type=int, default=0,
                    help="chain index within the baseline sequence (default 0)")
    ap.add_argument("--chain", default="A", help="PyMOL chain id to colour (default A)")
    ap.add_argument("--chain-index", type=int, default=0,
                    help="0-based chain index within the ProteinMPNN sequence (default 0)")
    ap.add_argument("--offset", type=int, default=1,
                    help="residue number of the first scored position (default 1)")
    ap.add_argument("--object", default="monomer",
                    help="PyMOL object name to colour (default 'monomer')")
    ap.add_argument("--out", required=True, help="output .pml path")
    ap.add_argument("--csv", default=None,
                    help="output CSV path (default: alongside --out)")
    args = ap.parse_args()

    records = list(read_fasta(args.fasta))
    if len(records) < 2:
        sys.exit("need the native record plus at least one design")

    native = split_chain(records[0][1], args.chain_index)
    designs = [split_chain(seq, args.chain_index) for _, seq in records[1:]]

    bad = [i for i, d in enumerate(designs) if len(d) != len(native)]
    if bad:
        sys.exit(f"{len(bad)} design(s) differ in length from the native sequence; "
                 "check --chain-index")

    n_pos, n_des = len(native), len(designs)

    base_constraint = None
    if args.baseline:
        brecs = list(read_fasta(args.baseline))
        if len(brecs) < 2:
            sys.exit("baseline FASTA needs the native record plus designs")
        bdesigns = [split_chain(s, args.baseline_chain_index) for _, s in brecs[1:]]
        if any(len(d) != n_pos for d in bdesigns):
            sys.exit("baseline designs differ in length from the complex designs; "
                     "check --baseline-chain-index")
        base_constraint = [1.0 - entropy([d[i] for d in bdesigns]) / LOG20
                           for i in range(n_pos)]

    rows = []
    for i in range(n_pos):
        column = [d[i] for d in designs]
        h = entropy(column)
        h_norm = h / LOG20
        constraint = 1.0 - h_norm
        counts = Counter(column)
        modal, modal_n = counts.most_common(1)[0]
        row = {
            "resi": args.offset + i,
            "native": native[i],
            "modal": modal,
            "modal_frac": round(modal_n / n_des, 4),
            "n_distinct": len(counts),
            "entropy_nats": round(h, 4),
            "entropy_norm": round(h_norm, 4),
            "constraint": round(constraint, 4),
            "recovery": int(modal == native[i]),
        }
        if base_constraint is not None:
            row["constraint_alone"] = round(base_constraint[i], 4)
            row["delta_constraint"] = round(constraint - base_constraint[i], 4)
        rows.append(row)

    csv_path = args.csv or os.path.splitext(args.out)[0] + ".csv"
    os.makedirs(os.path.dirname(os.path.abspath(csv_path)) or ".", exist_ok=True)
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Which column drives the colouring, and over what range.
    key = "delta_constraint" if base_constraint is not None else "constraint"
    hi = max(max(r[key] for r in rows), 1e-6)
    lo = 0.0 if base_constraint is not None else 0.0

    # Thirds of the range, for the written justification.
    vals = sorted(r[key] for r in rows)
    q1 = vals[len(vals) // 3]
    q2 = vals[2 * len(vals) // 3]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("# Per-position sequence constraint from the ProteinMPNN ensemble.\n")
        fh.write(f"# source: {os.path.basename(args.fasta)}  designs: {n_des}  "
                 f"positions: {n_pos}\n")
        if base_constraint is not None:
            fh.write(f"# baseline (monomer alone): {os.path.basename(args.baseline)}\n")
            fh.write("# colouring by DELTA constraint: the entropy drop caused by the\n")
            fh.write("# partner. This isolates interface constraint from fold constraint.\n")
        else:
            fh.write("# constraint = 1 - H/log(20); 1 = invariant, 0 = freely variable.\n")
            fh.write("# NOTE: without --baseline this mixes interface constraint with\n")
            fh.write("# fold constraint. Run the monomer-alone control before reading\n")
            fh.write("# the colouring as a map of the interface.\n")
        fh.write("# red = constrained, yellow = intermediate, blue = variable.\n\n")
        fh.write(f"alter {args.object} and chain {args.chain}, b=0.0\n")
        for r in rows:
            fh.write(f"alter {args.object} and chain {args.chain} and resi {r['resi']}, "
                     f"b={r[key]:.4f}\n")
        fh.write("\nrebuild\n")
        fh.write(f"spectrum b, blue_yellow_red, {args.object} and chain {args.chain}, "
                 f"minimum={lo:.4f}, maximum={hi:.4f}\n")

    recovery = sum(r["recovery"] for r in rows) / n_pos
    print(f"positions     : {n_pos}")
    print(f"designs       : {n_des}")
    print(f"modal recovery: {recovery:.1%} of positions match the native residue")
    print(f"colouring on  : {key}")
    print(f"              : tertile cuts at {q1:.3f} and {q2:.3f} "
          f"(blue < {q1:.3f} <= yellow < {q2:.3f} <= red)")
    if base_constraint is None:
        print("  ! no --baseline given: this score mixes interface constraint with")
        print("    fold constraint. Run the monomer-alone control before presenting")
        print("    the colouring as a map of the interface.")
    else:
        gained = sum(1 for r in rows if r["delta_constraint"] > 0.1)
        print(f"interface     : {gained} position(s) gain >0.1 constraint in complex")
    print(f"wrote {csv_path}")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
