#!/usr/bin/env python3
"""Deterministic synthetic fixtures for score_constraints.py.

These are NOT biological data. They are planted patterns with a known answer,
used to show that the constraint score and the monomer-alone control recover
what was put in. Two fixtures are written:

  graded.fa          one ensemble, three blocks of known variability
  complex.fa         paired control, monomer IN COMPLEX
  monomer_alone.fa   paired control, monomer ALONE

Layout of both paired files (30 positions, three 10-residue blocks):

  pos  1-10  fold core  invariant in BOTH   -> delta constraint ~ 0
  pos 11-20  interface  invariant in COMPLEX, variable ALONE -> delta large
  pos 21-30  free       variable in BOTH    -> delta ~ 0

Usage:  python make_fixtures.py --out ../mpnn_out
"""
import argparse, os, random

AA = "ACDEFGHIKLMNPQRSTVWY"
N_DESIGN = 50
SEED = 20261208


def write_fasta(path, native, designs, tag):
    with open(path, "w") as fh:
        fh.write(f">native, {tag}\n{native}\n")
        for i, d in enumerate(designs, 1):
            fh.write(f">design_{i:03d}, {tag}\n{d}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = random.Random(SEED)

    # ---- fixture 1: graded constraint, one ensemble -------------------------
    # block 1 fixed (1 letter), block 2 three letters, block 3 all twenty
    native = "A" * 10 + "D" * 10 + "K" * 10
    designs = []
    for _ in range(N_DESIGN):
        s = "A" * 10
        s += "".join(rng.choice("DEN") for _ in range(10))
        s += "".join(rng.choice(AA) for _ in range(10))
        designs.append(s)
    write_fasta(os.path.join(a.out, "graded.fa"), native, designs,
                "SYNTHETIC FIXTURE: fixed | 3-letter | 20-letter blocks")

    # ---- fixture 2: paired control -----------------------------------------
    # interface block is invariant with the partner, 10-letter without it
    rng = random.Random(SEED + 1)
    native = "A" * 10 + "W" * 10 + "K" * 10
    complex_designs, alone_designs = [], []
    for _ in range(N_DESIGN):
        core = "A" * 10                                   # fold core, both
        free = "".join(rng.choice(AA) for _ in range(10))  # free, complex
        complex_designs.append(core + "W" * 10 + free)
    for _ in range(N_DESIGN):
        core = "A" * 10
        iface = "".join(rng.choice(AA[:10]) for _ in range(10))  # free alone
        free = "".join(rng.choice(AA) for _ in range(10))
        alone_designs.append(core + iface + free)
    write_fasta(os.path.join(a.out, "complex.fa"), native, complex_designs,
                "SYNTHETIC FIXTURE: monomer in complex")
    write_fasta(os.path.join(a.out, "monomer_alone.fa"), native, alone_designs,
                "SYNTHETIC FIXTURE: monomer alone")
    print(f"seed {SEED}, {N_DESIGN} designs per ensemble")
    print("wrote graded.fa, complex.fa, monomer_alone.fa to", a.out)


if __name__ == "__main__":
    main()
