# protein-screening-tools

Small, dependency-light Python tools for screening protein structure predictions,
sequence ensembles and aggregation kinetics. Each script runs standalone from the
command line, reads and writes plain CSV/JSON/FASTA, and states its assumptions in
its own docstring.

## Why these look the way they do

The tools share one commitment: **the pass condition is written down before the
data is seen.** Screening work goes wrong when a threshold is chosen after the
results are on screen, so each script fixes its criteria in code, reports what
passed and what failed, and says plainly when a result is not robust.

Three habits follow from that:

- **Pre-registered thresholds.** `eval_interface.py` sets its acceptance criteria
  at the top of the file, turning "does this interface hold up?" into a test with
  a stated pass condition rather than a judgement made after the fact.
- **Controls alongside the measurement.** `score_constraints.py` scores a sequence
  ensemble against a paired monomer-alone control, so a signal has something to be
  a signal *against*.
- **Fixtures with known answers.** `make_fixtures.py` writes deterministic synthetic
  data containing planted patterns. If the analysis cannot recover what was planted,
  the analysis is wrong, and that is checkable before any real data is touched.

`score_strains.py` goes further and attacks its own result: after ranking by a
weighted sum, it perturbs every weight repeatedly and reports how often the leader
stays in front. A ranking that survives re-weighting is a result; one that does not
is a coin toss, and the script says so.

## Contents

| Script | What it does |
|---|---|
| `src/make_af3_jobs.py` | Generates AlphaFold Server job files from a components CSV and a complexes list, so a folding campaign lives in version control rather than in a browser. |
| `src/eval_interface.py` | Walks a directory of AlphaFold 3 results, collects confidence scores, and applies fixed acceptance criteria to each predicted interface. |
| `src/score_constraints.py` | Scores positional constraint across a sequence ensemble against a paired monomer-alone control. |
| `src/make_fixtures.py` | Writes deterministic synthetic FASTA fixtures with planted, known-answer patterns for testing the above. |
| `src/phase_plane.py` | Rate-versus-extent analysis of aggregation progress curves, separating a delayed curve from a genuinely slower one without reducing each to a half-time. |
| `src/score_strains.py` | Multi-criteria ranking under hard filters, with a sensitivity analysis over the weights. |

## Usage

Every script is self-documenting:

```
python src/<script>.py --help
```

Example fixtures produced by `make_fixtures.py` are in `examples/fixtures/`. They are
synthetic by construction and are not biological data.

## Requirements

Python 3.9 or later. `phase_plane.py` uses NumPy; the rest use only the standard library.

## Licence

MIT. See `LICENSE`.
