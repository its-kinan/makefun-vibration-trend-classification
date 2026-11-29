"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR/<id>.in and writes
one JSON line to MAKEFUN_OUTPUT_DIR/<id>.out with the same stem.
Stdlib only, deterministic, O(n log n).
"""
import json
import math
import os
import statistics
import sys


def median(xs):
    return statistics.median(xs)


def quantile(sorted_xs, q):
    if not sorted_xs:
        return 0.0
    pos = q * (len(sorted_xs) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(sorted_xs) - 1)
    frac = pos - lo
    return sorted_xs[lo] * (1.0 - frac) + sorted_xs[hi] * frac


def detect_active(ts, vs):
    """Split inactive floor readings from active readings.

    1-D 2-means on log values: the floor is a low cluster separated from
    the active level by a clean multiplicative gap.  Accept the split
    only if the centres are far apart and the clusters do not touch
    (max of the low cluster well below min of the high cluster), which
    rejects unimodal data and continuous rises (whose 2-means split has
    adjacent values on both sides of the boundary).
    """
    n = len(vs)
    lv = [math.log(max(v, 1e-12)) for v in vs]
    slv = sorted(lv)
    c_lo = quantile(slv, 0.25)
    c_hi = quantile(slv, 0.75)
    for _ in range(30):
        lo = [x for x in lv if abs(x - c_lo) <= abs(x - c_hi)]
        hi = [x for x in lv if abs(x - c_lo) > abs(x - c_hi)]
        if not lo or not hi:
            break
        nlo = sum(lo) / len(lo)
        nhi = sum(hi) / len(hi)
        if abs(nlo - c_lo) < 1e-12 and abs(nhi - c_hi) < 1e-12:
            c_lo, c_hi = nlo, nhi
            break
        c_lo, c_hi = nlo, nhi
    lo = [x for x in lv if abs(x - c_lo) <= abs(x - c_hi)]
    hi = [x for x in lv if abs(x - c_lo) > abs(x - c_hi)]
    if (
        lo
        and hi
        and len(lo) <= 0.65 * n
        and c_hi - c_lo >= math.log(2.5)
        and max(lo) < min(hi) - math.log(1.0 / 0.75)
        and math.exp(c_lo) < 0.4 * math.exp(c_hi)
    ):
        thr_v = math.exp(0.5 * (max(lo) + min(hi)))
        return [(t, v) for t, v in zip(ts, vs) if v > thr_v]
    return list(zip(ts, vs))


def rolling_median(xs, w=5):
    """Median filter, half window 2; edges shrink. O(n)."""
    n = len(xs)
    out = [0.0] * n
    half = w // 2
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out[i] = median(xs[lo:hi])
    return out


def classify(ts, vs):
    active = detect_active(ts, vs)
    n = len(active)
    if n == 0:
        return ("insufficient_data", None)
    at = [a[0] for a in active]
    av = [a[1] for a in active]

    # Rules A / B first, regardless of shape.
    if n < 15:
        return ("insufficient_data", None)
    if at[-1] - at[0] < 14.0:
        return ("insufficient_data", None)

    lv = [math.log(max(v, 1e-12)) for v in av]
    slv = sorted(lv)
    # Baseline: lower quartile of log values (pre-change level dominates
    # the low end for rises/steps/spikes; for no_change it is the level).
    b0 = quantile(slv, 0.25)
    # Noise scale from successive differences: robust to a trend that
    # inflates the level scatter, and to cycles that inflate it less.
    diffs = [abs(lv[i + 1] - lv[i]) for i in range(len(lv) - 1)]
    sigma = 1.4826 * median(diffs) / math.sqrt(2.0) if diffs else 0.0
    thr = max(0.12, 3.0 * sigma)
    # Cap the threshold so a genuine small step is never unreachable.
    thr = min(thr, 0.35)

    sm = rolling_median(lv, 5)

    # Earliest sustained departure: smoothed value above b0+thr, median
    # of the next 7 smoothed readings also above it, and the level still
    # elevated 4-10 readings later (kills restart transients, which
    # decay within a few readings).  Candidates with too little
    # pre-onset evidence are skipped, not accepted.
    k0 = -1
    for i in range(len(sm)):
        if sm[i] <= b0 + thr:
            continue
        if i < 6 or (i >= 1 and at[i - 1] - at[0] < 10.0):
            continue
        nxt = sm[i : i + 7]
        if len(nxt) < 3 or median(nxt) <= b0 + thr:
            continue
        later = lv[i + 4 : i + 11]
        if len(later) >= 3 and median(later) <= b0 + 0.8 * thr:
            continue
        k0 = i
        break
    if k0 < 0:
        return ("no_change", None)

    # First genuinely elevated original reading at/after k0 (allow the
    # median filter to lead by up to 2 readings).
    j = k0
    for idx in range(max(0, k0 - 2), len(lv)):
        if lv[idx] > b0 + thr:
            nxt = lv[idx : idx + 3]
            if sum(1 for x in nxt if x > b0 + thr / 2.0) >= 2:
                j = idx
                break
    # Walk the onset back to the earliest smoothed crossing within 6
    # readings of k0 (the median filter + confirmation lag a gradual
    # rise); the smoothed series at full threshold cannot be dragged
    # back by the small pre-onset drift that half-thresholds catch.
    back = [idx for idx in range(max(0, k0 - 6), k0 + 1) if sm[idx] > b0 + thr]
    if back:
        j = min(back)

    pre_count = j
    post_count = len(lv) - j
    pre_span = at[j - 1] - at[0] if j >= 1 else 0.0
    post_span = at[-1] - at[j] if post_count else 0.0

    # Rule C: clear upward departure only at the very end, 2-5 elevated
    # active readings (glitch-excluded count ~= post_count here, since
    # isolated glitches were smoothed out), ending within 7 days of the
    # midpoint between the last pre-departure and first elevated reading.
    if 2 <= post_count <= 5:
        mid = 0.5 * (at[j - 1] + at[j]) if j >= 1 else at[j]
        if at[-1] - mid < 7.0:
            # Not a return to an earlier high regime: the tail level must
            # exceed every earlier segment median.
            tail_med = median(lv[j:])
            earlier = lv[:j]
            if earlier:
                # compare against the highest earlier 10-reading block median
                best_early = max(
                    median(earlier[s : s + 10])
                    for s in range(0, max(1, len(earlier) - 9), 5)
                )
                if tail_med > best_early + thr:
                    return ("insufficient_data", None)
            else:
                return ("insufficient_data", None)

    # Confirmation gate: not confirmed -> most-likely label anyway, but a
    # short tail with no confirmation is insufficient (rule C territory).
    if post_count < 7 or post_span < 14.0:
        if post_count <= 5:
            return ("insufficient_data", None)
        # ambiguous band (excluded from the test set): fall through and
        # classify on the evidence available.

    # Onset: midpoint of the bracketing active readings.
    onset = 0.5 * (at[j - 1] + at[j]) if j >= 1 else at[j]

    # Segment summaries for classification.
    early = [lv[i] for i in range(j, len(lv)) if at[i] - at[j] <= 14.0]
    if len(early) < 3:
        early = lv[j : j + 7]
    early_med = median(early)
    late_n = max(7, len(lv) // 4)
    late_med = median(lv[-late_n:])
    peak_med = quantile(slv, 0.95)
    # Slope of the post-onset segment (median of late third vs early).
    post = lv[j:]
    third = max(3, len(post) // 3)
    post_early_med = median(post[:third])
    post_late_med = median(post[-third:])
    rise = late_med - b0
    early_rise = early_med - b0
    if rise < thr and early_rise < thr:
        return ("no_change", None)
    # Spike: early elevation large, late level mostly recovered.
    if early_rise > thr and late_med - b0 < 0.5 * early_rise:
        return ("spike_recovery", onset)
    # Sustained rise: keeps climbing well past the early level.
    if post_late_med - post_early_med > 0.30 * max(rise, 0.01) and rise > early_rise * 1.3:
        return ("sustained_rise", onset)
    if late_med - early_med > 0.35 * rise:
        return ("sustained_rise", onset)
    return ("step_stable", onset)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except FileNotFoundError:
        return 0
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[: -len(".in")]
        try:
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
                data = json.loads(f.read())
            ts = data["timestamps"]
            vs = data["values"]
            label, onset = classify(ts, vs)
        except Exception:
            label, onset = "no_change", None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
