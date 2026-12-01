"""Vibration trend classification and onset estimation.

Reads a JSON object {"timestamps": [...], "values": [...]} from each .in file
in MAKEFUN_INPUT_DIR and writes {"label": ..., "onset_time": ...} to the
matching .out file in MAKEFUN_OUTPUT_DIR.

Method outline:
  1. Split off the low "floor" readings logged during inactive periods: in
     sorted value order they form a tight low cluster separated from the
     active readings by a large multiplicative gap.
  2. Apply the insufficient_data gates on the active readings (count, span).
  3. Work in log space (effects are multiplicative). Flag isolated glitches,
     build a robust local level curve, and estimate the baseline from the
     head of the series (a confirmable change always leaves at least six
     readings spanning ten days before its onset, so the head is baseline).
  4. Find the first sustained upward departure of the level curve, confirm
     it against the full departure size, then classify its shape: recovery
     toward the baseline -> spike_recovery; still rising at the end ->
     sustained_rise; a new flat level -> step_stable. Unconfirmable tail
     departures follow the brief's rule C.
"""

import json
import math
import os
from bisect import bisect_left, bisect_right

LOG = math.log


def median(vals):
    s = sorted(vals)
    n = len(s)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def split_floor(t, v):
    """Drop the low inactive floor cluster, if one is clearly separated."""
    n = len(v)
    order = sorted(range(n), key=lambda i: v[i])
    sv = [v[i] for i in order]
    best_ratio = 1.0
    best_k = -1
    lim = int(0.7 * n)
    for i in range(n - 1):
        if i + 1 > lim:
            break
        if sv[i] > 0.0:
            r = sv[i + 1] / sv[i]
            if r > best_ratio:
                best_ratio = r
                best_k = i
    inactive = [False] * n
    if best_k >= 0 and best_ratio >= 1.45:
        upper_med = median(sv[best_k + 1:])
        if sv[best_k] < 0.5 * upper_med:
            for j in range(best_k + 1):
                inactive[order[j]] = True
    at = [t[i] for i in range(n) if not inactive[i]]
    av = [v[i] for i in range(n) if not inactive[i]]
    return at, av


def flag_glitches(x):
    """An isolated reading far from both its preceding and following
    neighbours (which agree with each other) is a sensor glitch."""
    m = len(x)
    g = [False] * m
    thr = LOG(3.0)
    agree = LOG(2.0)
    for i in range(m):
        before = x[max(0, i - 4):i]
        after = x[i + 1:i + 5]
        if len(before) >= 2 and len(after) >= 2:
            mb = median(before)
            ma = median(after)
            if abs(x[i] - mb) > thr and abs(x[i] - ma) > thr and abs(mb - ma) < agree:
                g[i] = True
    return g


def level_curve(at, x, g):
    """Robust local level: median of log-values within +-1 day, using at
    least 5 and at most 41 neighbouring readings, glitches excluded."""
    m = len(x)
    L = [0.0] * m
    for i in range(m):
        lo = bisect_left(at, at[i] - 1.0)
        hi = bisect_right(at, at[i] + 1.0)
        if hi - lo < 5:
            lo = max(0, i - 2)
            hi = min(m, i + 3)
        if hi - lo > 41:
            lo = max(0, i - 20)
            hi = min(m, lo + 41)
        vals = [x[j] for j in range(lo, hi) if not g[j]]
        if not vals:
            vals = [x[j] for j in range(lo, hi)]
        L[i] = median(vals)
    return L


def classify(t, v):
    at, av = split_floor(t, v)
    m = len(at)
    if m < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    x = [LOG(u) for u in av]
    g = flag_glitches(x)
    L = level_curve(at, x, g)

    # Baseline from the head of the active series.
    head = [i for i in range(m) if at[i] <= at[0] + 12.0]
    if len(head) < 6:
        head = list(range(min(m, 8)))
    mu0 = median([L[i] for i in head])
    resid = [abs(x[i] - L[i]) for i in range(m) if not g[i]]
    sig = max(1.4826 * median(resid), 0.02)
    delta = min(max(LOG(1.15), 2.5 * sig), LOG(1.30))
    th_cross = mu0 + 0.5 * delta
    th_full = mu0 + delta
    rise_gap = max(LOG(1.12), 2.5 * sig)

    def onset_mid(j0):
        return round(0.5 * (at[j0 - 1] + at[j0]), 4)

    def extend_onset(a):
        """If the accepted segment opens with a long stable plateau (the
        level was sitting at an earlier operating level) and the real
        departure only leaves that plateau later, the onset is where the
        plateau ends, not where the segment started."""
        lo = hi = L[a]
        j = a
        while j + 1 < m:
            nlo = min(lo, L[j + 1])
            nhi = max(hi, L[j + 1])
            if nhi - nlo > 0.85 * delta:
                break
            lo, hi = nlo, nhi
            j += 1
        if j - a + 1 >= 5 and at[j] - at[a] >= 5.0 and j + 1 < m:
            stretch_level = median(L[a:j + 1])
            third = max(1, (m - a) // 3)
            if median(L[m - third:]) - stretch_level >= delta:
                return round(0.5 * (at[j] + at[j + 1]), 4)
        return onset_mid(a)

    def shape_of(seg):
        third = max(1, len(seg) // 3)
        if median(seg[-third:]) - median(seg[:third]) > rise_gap:
            return "sustained_rise"
        return "step_stable"

    def spike_test(a, pk, pi, end):
        """A genuine multi-reading, multi-day peak that then recovers
        toward the baseline, in a confirmable post-onset group."""
        if pk < th_full:
            return False
        if m - a < 7 or at[-1] - at[a] < 14.0:
            return False
        after = L[pi + 1:]
        if len(after) < 4:
            return False
        elev = [i for i in range(a, pi + 1) if not g[i] and x[i] > th_cross]
        if len(elev) < 3 or at[elev[-1]] - at[elev[0]] < 1.0:
            return False
        near = [i for i in range(a, end) if L[i] >= mu0 + 0.8 * (pk - mu0)]
        if len(near) < 3 or at[near[-1]] - at[near[0]] < 1.0:
            # A brief overshoot or restart transient, not a real spike.
            return False
        # The level the series settles at after the peak (a low quantile,
        # so a noisy recovery tail does not hide the return).
        settled = sorted(after)[max(0, int(0.4 * len(after)) - 1)]
        if settled - mu0 > 0.55 * (pk - mu0):
            return False
        return True

    def tail_decision(a):
        """An unconfirmable departure at the end: the brief's rule C, else
        a best-guess shape when the departure is decisively large."""
        elev = [i for i in range(a, m) if not g[i] and x[i] > th_full]
        e = len(elev)
        c_time = at[-1] - 0.5 * (at[a - 1] + at[a])
        earlier = [i for i in range(a - 1) if not g[i] and x[i] > th_full]
        if 2 <= e <= 5 and c_time < 7.0 and len(earlier) < 2:
            # A clear departure only at the very end. (If similar heights
            # already occurred earlier, it is a recurring effect, not C.)
            return "insufficient_data", None
        seg = L[a:]
        third = max(1, len(seg) // 3)
        if e >= 2 and max(median(seg), median(seg[-third:])) >= mu0 + 1.5 * delta:
            return shape_of(seg), onset_mid(a)
        return None

    # Maximal runs of the level curve above the crossing threshold.
    runs = []
    i = 0
    while i < m:
        if L[i] > th_cross:
            j = i
            while j + 1 < m and L[j + 1] > th_cross:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1

    for (a, b) in runs:
        if a < 6 or at[a - 1] - at[0] < 10.0:
            continue  # too early to be a confirmable change
        terminal = b == m - 1
        seg = L[a:]
        if terminal:
            pk = max(seg)
            pi = a + seg.index(pk)
        else:
            pk = max(L[a:b + 1])
            pi = a + L[a:b + 1].index(pk)
        if spike_test(a, pk, pi, m if terminal else b + 1):
            return "spike_recovery", onset_mid(a)
        if not terminal:
            # A mid-series elevation that is not a spike is a temporary
            # effect; only a tail departure can still change the verdict.
            if a >= m - 6:
                got = tail_decision(a)
                if got is not None:
                    return got
            continue
        # Terminal run: a step or a rise, if it confirms.
        if m - a >= 7 and at[-1] - at[a] >= 14.0:
            third = max(1, len(seg) // 3)
            if max(median(seg), median(seg[-third:])) >= th_full:
                return shape_of(seg), extend_onset(a)
        got = tail_decision(a)
        if got is not None:
            return got

    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
