#!/usr/bin/env python3
"""Apply the chassis selection criteria to a candidate strain table.

Hard filters are binary and applied first; a strain failing any of them is
excluded regardless of its score. Surviving strains are ranked by a weighted
sum of the scored criteria, with the weights fixed in `WEIGHTS` below, before
any candidate is rated.

Because a weighted sum invites false precision, the script also runs a
sensitivity analysis: it perturbs every weight repeatedly and reports how often
the leading candidate stays in front. A ranking that survives re-weighting is a
result; one that does not is a coin toss, and the script says so.

Input CSV columns
-----------------
    id, E1..E6            hard filters: y / n
    D1..D10               scored criteria: 0-3
    note                  free text (ignored)

Usage
-----
    python score_strains.py --strains strains.csv --out ranking.csv
"""

import argparse
import csv
import random
import sys

# --- criteria fixed before scoring ---------------------------------------
HARD = {
    "E1": "risk group 1 / non-pathogenic",
    "E2": "genetically tractable",
    "E3": "reproducible laboratory biofilm",
    "E4": "genetically defined matrix machinery",
    "E5": "standard growth requirements",
    "E6": "complete annotated genome",
}
WEIGHTS = {
    "D1": 5,   # proteinaceous self-assembling matrix
    "D2": 5,   # dedicated secretion pathway for the subunit
    "D3": 4,   # published display precedent
    "D4": 4,   # experimental structures available
    "D5": 4,   # monomer tractable for redesign
    "D6": 3,   # growth rate and density
    "D7": 3,   # tolerance of genetic burden
    "D8": 3,   # endotoxin-free / GRAS
    "D9": 2,   # monoculture biofilm
    "D10": 2,  # non-sporulating
}
MAX_RATING = 3
PERTURB = 0.30      # +/- 30% on every weight
N_TRIALS = 2000
# -------------------------------------------------------------------------


def truthy(v):
    return str(v).strip().lower() in {"y", "yes", "true", "1", "pass"}


def load(path):
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if (r.get("id") or "").strip()]
    if not rows:
        sys.exit(f"no candidate rows in {path}")
    return rows


def rating(row, key):
    raw = (row.get(key) or "").strip()
    if raw == "":
        return 0.0
    try:
        v = float(raw)
    except ValueError:
        sys.exit(f"{row['id']}: {key} is not a number ({raw!r})")
    if not 0 <= v <= MAX_RATING:
        sys.exit(f"{row['id']}: {key}={v} outside 0-{MAX_RATING}")
    return v


def score(row, weights):
    return sum(weights[k] * rating(row, k) for k in weights)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--strains", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    rows = load(args.strains)
    ceiling = sum(WEIGHTS.values()) * MAX_RATING

    passed, excluded = [], []
    for r in rows:
        failed = [k for k in HARD if not truthy(r.get(k))]
        if failed:
            excluded.append((r["id"], failed))
        else:
            passed.append(r)

    print(f"candidates      : {len(rows)}")
    for sid, failed in excluded:
        print(f"  excluded      : {sid}  fails {', '.join(failed)} "
              f"({HARD[failed[0]]})")
    if not passed:
        sys.exit("no candidate passes the hard filters")

    ranked = sorted(passed, key=lambda r: score(r, WEIGHTS), reverse=True)
    for r in ranked:
        s = score(r, WEIGHTS)
        r["score"] = round(s, 2)
        r["score_pct"] = round(100 * s / ceiling, 1)

    # --- sensitivity of the ranking to the weights -----------------------
    rng = random.Random(args.seed)
    leader = ranked[0]["id"]
    held = 0
    for _ in range(N_TRIALS):
        w = {k: v * (1 + rng.uniform(-PERTURB, PERTURB)) for k, v in WEIGHTS.items()}
        top = max(passed, key=lambda r: score(r, w))
        if top["id"] == leader:
            held += 1
    stability = held / N_TRIALS

    fields = ["id", "score", "score_pct"] + list(WEIGHTS) + ["note"]
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(ranked)

    print(f"\nranking (max possible {ceiling:.0f}):")
    for i, r in enumerate(ranked, 1):
        print(f"  {i}. {r['id']:<34} {r['score']:>6.1f}  ({r['score_pct']:>4.1f}%)")

    print(f"\nsensitivity     : leader unchanged in {stability:.1%} of {N_TRIALS} "
          f"trials at +/-{PERTURB:.0%} on every weight")
    if stability < 0.80:
        print("  -> the ranking is NOT robust to re-weighting. Do not present the")
        print("     score as the reason for the choice; decide on the hard filters")
        print("     and on a pilot experiment instead.")
    else:
        print("  -> the ranking is robust to reasonable re-weighting.")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
