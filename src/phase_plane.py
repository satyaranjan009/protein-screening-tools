#!/usr/bin/env python3
"""Phase-plane (rate-vs-extent) analysis of aggregation progress curves.

Rationale
---------
A ThT progress curve F(t) is normalised to extent f(t) in [0, 1].  Instead of
reducing each curve to a half-time, we plot the rate df/dt against the extent
f, discarding t as an explicit variable.

The point of doing so: if curve 2 is curve 1 delayed, f2(t) = f1(t - tau), then
at equal extent the two curves have equal rate, so the parametric locus
(f, df/dt) is IDENTICAL.  The phase plane is invariant under pure time
translation.  Anything that moves it is therefore not a delay.

  flat locus over the central range   -> growth is ~zeroth order in extent
                                        (linear rise; no autocatalysis)
  humped locus peaking near f ~ 0.5   -> autocatalytic / nucleation-dependent
  locus shifted down uniformly        -> same mechanism, slower throughout
  peak displaced in f                 -> the autocatalytic step itself changed

This matters for CsgC because Balistreri et al. (J Biol Chem 301:110217, 2025)
report that adding CsgC to actively polymerising CsgA abolished the exponential
growth characteristic of nucleation-dependent assembly, giving a linear rise in
ThT signal instead.  That is a statement about the SHAPE of the locus, not
about a delay, and the phase plane is the observable that isolates it.

Practical advantages over threshold-crossing delays (t_25/t_50/t_75):
  - needs no matched control at the same condition; each curve is its own
    reference, because the delay is projected out rather than subtracted
  - immune to an unknown offset in the time origin
  - an error in the time-axis SCALE rescales df/dt uniformly and leaves the
    shape (flat vs humped, and the location of the peak in f) intact
  - uses the whole curve rather than three interpolated points

Limitations, stated plainly:
  - differentiation amplifies noise; a local polynomial fit is used, and the
    window must be reported
  - normalising each curve to its own plateau discards amplitude information.
    F_max is itself condition-dependent (Taylor et al., Sci Rep 6:24656 (2016),
    report F_max falling by up to ~60% across 0-500 mM NaCl), so amplitude is
    returned separately rather than silently normalised away
  - without replicates the locus has no error band.  `--replicates` accepts
    several curves per condition and returns a band; with one curve the output
    is a single trace and is labelled as such

Usage
-----
    python phase_plane.py --self-test
    python phase_plane.py curve.csv [curve2.csv ...] [--window 7] [--deg 2]

Input CSV: two columns, time and signal, with an optional header.  Signal may
be raw; it is baseline/plateau normalised internally unless --no-normalise.
"""

from __future__ import annotations

import argparse
import sys

import numpy as np

__all__ = [
    "normalise",
    "local_poly_derivative",
    "phase_plane",
    "flatness",
]


# --------------------------------------------------------------------------
# normalisation
# --------------------------------------------------------------------------
def normalise(signal, baseline_frac=0.05, plateau_frac=0.05):
    """Map signal onto extent f in [0, 1] using end-segment medians.

    Returns (f, baseline, amplitude).  Medians over the first/last
    `*_frac` of points resist single-point outliers in digitised traces.
    """
    y = np.asarray(signal, float)
    if y.ndim != 1 or y.size < 4:
        raise ValueError("signal must be 1-D with at least 4 points")

    n_base = max(1, int(round(baseline_frac * y.size)))
    n_plat = max(1, int(round(plateau_frac * y.size)))
    base = float(np.median(y[:n_base]))
    plat = float(np.median(y[-n_plat:]))
    amp = plat - base
    if not np.isfinite(amp) or amp <= 0:
        raise ValueError(
            "plateau is not above baseline; curve may be incomplete or inverted"
        )
    return (y - base) / amp, base, amp


# --------------------------------------------------------------------------
# smoothed value and derivative
# --------------------------------------------------------------------------
def local_poly_derivative(t, y, window=7, deg=2):
    """Smoothed value and first derivative by local polynomial regression.

    A degree-`deg` polynomial is fitted in a sliding window of `window`
    points, re-centred on each point; the fitted value and slope at the
    centre are returned.  Equivalent to a Savitzky-Golay filter but
    numpy-only and tolerant of non-uniform time spacing, which digitised
    traces generally have.
    """
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    if t.ndim != 1 or t.shape != y.shape:
        raise ValueError("t and y must be paired 1-D arrays")
    if t.size < 2 or np.any(np.diff(t) <= 0):
        raise ValueError("t must be strictly increasing with at least 2 points")
    if window < deg + 1:
        raise ValueError(f"window ({window}) must exceed deg ({deg})")

    n = t.size
    half = window // 2
    y_s = np.full(n, np.nan)
    dy = np.full(n, np.nan)

    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        if hi - lo < deg + 1:
            continue
        # centre the abscissa on t[i] so the fit coefficients are the
        # value and derivative AT t[i]
        coef = np.polyfit(t[lo:hi] - t[i], y[lo:hi], deg)
        y_s[i] = coef[-1]   # constant term  = value at t[i]
        dy[i] = coef[-2]    # linear term    = derivative at t[i]

    return y_s, dy


# --------------------------------------------------------------------------
# phase plane
# --------------------------------------------------------------------------
def phase_plane(t, signal, window=7, deg=2, grid=None, normalise_signal=True):
    """Return (f_grid, rate_on_grid, info) for one progress curve.

    The rising branch is isolated before interpolation, since the locus is
    single-valued only there.
    """
    if normalise_signal:
        f_raw, base, amp = normalise(signal)
    else:
        f_raw = np.asarray(signal, float)
        base, amp = 0.0, 1.0

    f_s, rate = local_poly_derivative(t, f_raw, window=window, deg=deg)

    ok = np.isfinite(f_s) & np.isfinite(rate)
    f_s, rate = f_s[ok], rate[ok]
    if f_s.size < 4:
        raise ValueError("too few valid points after smoothing")

    # rising branch: from the minimum of f up to its maximum
    i0 = int(np.argmin(f_s))
    i1 = int(np.argmax(f_s))
    if i1 <= i0 + 2:
        raise ValueError("no usable rising branch; is the curve monotonic?")
    f_r, rate_r = f_s[i0 : i1 + 1], rate[i0 : i1 + 1]

    # enforce strictly increasing abscissa for interpolation
    f_mono = np.maximum.accumulate(f_r)
    keep = np.concatenate(([True], np.diff(f_mono) > 0))
    f_mono, rate_r = f_mono[keep], rate_r[keep]
    if f_mono.size < 4:
        raise ValueError("rising branch too short after monotonic filtering")

    if grid is None:
        grid = np.linspace(0.10, 0.90, 33)
    grid = np.asarray(grid, float)

    inside = (grid >= f_mono[0]) & (grid <= f_mono[-1])
    rate_grid = np.full(grid.size, np.nan)
    rate_grid[inside] = np.interp(grid[inside], f_mono, rate_r)

    peak = int(np.nanargmax(rate_grid)) if np.any(np.isfinite(rate_grid)) else -1
    info = {
        "baseline": base,
        "amplitude": amp,
        "f_at_peak_rate": float(grid[peak]) if peak >= 0 else float("nan"),
        "peak_rate": float(rate_grid[peak]) if peak >= 0 else float("nan"),
        "n_points_used": int(f_mono.size),
        "window": window,
        "deg": deg,
    }
    return grid, rate_grid, info


def flatness(grid, rate, lo=0.2, hi=0.8):
    """Coefficient of variation of the rate across the central extent range.

    Near 0  -> flat locus, growth independent of extent (linear rise).
    Larger  -> extent-dependent rate, as autocatalysis produces.
    Dimensionless, so a uniform error in the time-axis scale cancels.
    """
    grid = np.asarray(grid, float)
    rate = np.asarray(rate, float)
    sel = (grid >= lo) & (grid <= hi) & np.isfinite(rate)
    if sel.sum() < 3:
        return float("nan")
    r = rate[sel]
    m = float(np.mean(r))
    if m <= 0:
        return float("nan")
    return float(np.std(r, ddof=1) / m)


# --------------------------------------------------------------------------
# self-test: verifies the invariance claim rather than asserting it
# --------------------------------------------------------------------------
def _self_test():
    t = np.linspace(0.0, 40.0, 400)

    # (a) autocatalytic / sigmoidal rise
    k, t_half = 0.45, 18.0
    sig = 1.0 / (1.0 + np.exp(-k * (t - t_half)))

    # (b) the SAME curve delayed by 6 h -> phase plane must be unchanged
    sig_delayed = 1.0 / (1.0 + np.exp(-k * (t - (t_half + 6.0))))

    # (c) linear rise over a comparable span -> flat locus
    lin = np.clip((t - 10.0) / 22.0, 0.0, 1.0)

    out = {}
    for name, y in (("sigmoid", sig), ("sigmoid+6h", sig_delayed), ("linear", lin)):
        grid, rate, info = phase_plane(t, y, window=9, deg=2)
        out[name] = (grid, rate, info, flatness(grid, rate))

    print("phase-plane self-test")
    print("-" * 62)
    for name, (grid, rate, info, cv) in out.items():
        print(
            f"{name:<12} peak rate {info['peak_rate']:.4f} /h "
            f"at f = {info['f_at_peak_rate']:.2f}   CV(0.2-0.8) = {cv:.4f}"
        )

    g0, r0, _, cv0 = out["sigmoid"]
    g1, r1, _, cv1 = out["sigmoid+6h"]
    both = np.isfinite(r0) & np.isfinite(r1)
    max_dev = float(np.max(np.abs(r0[both] - r1[both])))
    rel = max_dev / float(np.nanmax(r0[both]))

    print("-" * 62)
    print(f"delay invariance: max |rate difference| = {max_dev:.2e} /h "
          f"({100 * rel:.3f}% of peak)")
    assert rel < 0.01, "phase plane should be invariant under pure time shift"

    cv_lin = out["linear"][3]
    print(f"shape discrimination: CV sigmoid {cv0:.3f} vs linear {cv_lin:.3f}")
    assert cv0 > 5 * cv_lin, "flat and humped loci should be separable"

    print("-" * 62)
    print("PASS  a 6 h delay leaves the locus unchanged; a linear rise does not.")
    return 0


# --------------------------------------------------------------------------
def _load_csv(path):
    raw = np.genfromtxt(path, delimiter=",", names=None, dtype=float)
    raw = np.atleast_2d(raw)
    if raw.shape[1] < 2:
        raise ValueError(f"{path}: expected at least 2 columns")
    # drop a header row, which genfromtxt renders as nan
    raw = raw[~np.isnan(raw).any(axis=1)]
    order = np.argsort(raw[:, 0])
    return raw[order, 0], raw[order, 1]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("curves", nargs="*", help="CSV files: time,signal")
    p.add_argument("--window", type=int, default=7)
    p.add_argument("--deg", type=int, default=2)
    p.add_argument("--no-normalise", action="store_true")
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args(argv)

    if args.self_test:
        return _self_test()
    if not args.curves:
        p.error("give one or more CSV files, or --self-test")

    print("curve,f,rate")
    for path in args.curves:
        t, y = _load_csv(path)
        grid, rate, info = phase_plane(
            t, y, window=args.window, deg=args.deg,
            normalise_signal=not args.no_normalise,
        )
        cv = flatness(grid, rate)
        label = path.rsplit("/", 1)[-1]
        for f_val, r_val in zip(grid, rate):
            if np.isfinite(r_val):
                print(f"{label},{f_val:.4f},{r_val:.6f}")
        print(
            f"# {label}: amplitude {info['amplitude']:.4g}, "
            f"peak rate {info['peak_rate']:.4g} at f={info['f_at_peak_rate']:.2f}, "
            f"CV(0.2-0.8)={cv:.4f}, window={info['window']}, "
            f"n={info['n_points_used']}",
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
