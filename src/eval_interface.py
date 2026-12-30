#!/usr/bin/env python3
"""Collect AlphaFold 3 confidence scores and apply fixed acceptance criteria.

Walks a directory of AlphaFold Server results, reads every
*_summary_confidences.json, and writes one CSV row per prediction with the
scores that decide whether a modelled interface is taken as supported.

The thresholds below are set before any result is inspected. That is the point:
it turns "does the interaction survive redesign?" into a test with a stated
pass condition rather than a judgement made after seeing the structures.

Usage
-----
    python eval_interface.py --dir structures/ --out interface_scores.csv
"""

import argparse
import csv
import json
import os

# --- acceptance criteria, fixed in advance -------------------------------
IPTM_PASS = 0.60        # interface predicted TM-score, pair of interest
IPTM_FAIL = 0.40        # below this the interface is taken as disrupted
PTM_MIN = 0.50          # overall fold confidence floor
CLASH_MAX = 0.0         # any reported clash makes the model unusable
# -------------------------------------------------------------------------


def verdict(iptm, ptm, clash):
    if iptm is None:
        return "no_interface_score"
    if clash is not None and clash > CLASH_MAX:
        return "clash"
    if ptm is not None and ptm < PTM_MIN:
        return "low_fold_confidence"
    if iptm >= IPTM_PASS:
        return "preserved"
    if iptm < IPTM_FAIL:
        return "disrupted"
    return "ambiguous"


def _model_index(fn):
    """Trailing integer of ..._summary_confidences_<N>.json, else empty."""
    stem = fn[:-len(".json")] if fn.endswith(".json") else fn
    tail = stem.rsplit("_", 1)[-1]
    return int(tail) if tail.isdigit() else ""


def pair_iptm(summary):
    """Lowest off-diagonal chain-pair ipTM: the weakest modelled interface."""
    m = summary.get("chain_pair_iptm")
    if not m:
        return None
    vals = [m[i][j] for i in range(len(m)) for j in range(len(m)) if i != j]
    return min(vals) if vals else None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True, help="directory of AF3 result folders")
    ap.add_argument("--out", required=True, help="output CSV")
    args = ap.parse_args()

    rows = []
    for root, _dirs, files in os.walk(args.dir):
        for fn in files:
            # AlphaFold Server writes fold_<job>_summary_confidences_<N>.json,
            # one per model, so a plain endswith("summary_confidences.json") misses
            # every real file. Match the stem instead and keep the model index.
            if "summary_confidences" not in fn or not fn.endswith(".json"):
                continue
            path = os.path.join(root, fn)
            try:
                with open(path) as fh:
                    s = json.load(fh)
            except (OSError, json.JSONDecodeError) as exc:
                print(f"  ! {path}: {exc}")
                continue

            iptm = s.get("iptm")
            weakest = pair_iptm(s)
            ptm = s.get("ptm")
            clash = s.get("has_clash")
            decide_on = weakest if weakest is not None else iptm
            rows.append({
                "job": os.path.basename(root),
                "file": fn,
                "model": _model_index(fn),
                "iptm": iptm,
                "weakest_pair_iptm": None if weakest is None else round(weakest, 4),
                "ptm": ptm,
                "ranking_score": s.get("ranking_score"),
                "fraction_disordered": s.get("fraction_disordered"),
                "has_clash": clash,
                "verdict": verdict(decide_on, ptm, clash),
            })

    if not rows:
        print(f"no summary_confidences.json found under {args.dir}")
        return

    rows.sort(key=lambda r: (r["verdict"], r["job"]))
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"criteria: preserved if ipTM >= {IPTM_PASS}, disrupted if < {IPTM_FAIL}, "
          f"pTM floor {PTM_MIN}")
    counts = {}
    for r in rows:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    for k in sorted(counts):
        print(f"  {k:<22} {counts[k]}")
    print(f"wrote {args.out}  ({len(rows)} model(s))")


if __name__ == "__main__":
    main()
