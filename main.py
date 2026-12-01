#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads every <id>.in in MAKEFUN_INPUT_DIR (default /input): one JSON line
{"timestamps": [...], "values": [...]} per file.  Writes the matching
<id>.out in MAKEFUN_OUTPUT_DIR (default /output): one JSON line
{"label": ..., "onset_time": ...}.

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Python 3.13, standard library only, deterministic.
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


def split_floor(ts, vs):
    """Separate low inactive-period floor readings from active readings.

    Floor values form a tight low cluster.  Find the largest multiplicative
    gap in the sorted values (in the lower 70% of the range) and treat
    everything below it as floor when the cluster sits well under the
    active level.
    """
    n = len(vs)
    order = sorted(range(n), key=lambda i: vs[i])
    sv = [vs[i] for i in order]
    best_k = -1
    best_ratio = 1.45
    limit = int(0.7 * n)
    for k in range(1, n):
        if k > limit:
            break
        if sv[k - 1] <= 0:
            continue
        ratio = sv[k] / sv[k - 1]
        if ratio > best_ratio:
            best_ratio = ratio
            best_k = k
    if best_k > 0:
        upper_med = median(sv[best_k:])
        if sv[best_k - 1] < 0.5 * upper_med:
            cut = sv[best_k]
            at = [ts[i] for i in range(n) if vs[i] >= cut]
            av = [vs[i] for i in range(n) if vs[i] >= cut]
            if len(at) >= 4:
                return at, av
    return list(ts), list(vs)


def flag_glitches(x):
    """Isolated sensor glitches: a reading far from both the preceding and
    the following local medians while those medians agree with each other."""
    n = len(x)
    g = [False] * n
    log3 = LOG(3.0)
    log2 = LOG(2.0)
    for i in range(n):
        prev = x[max(0, i - 4):i]
        nxt = x[i + 1:i + 5]
        if not prev or not nxt:
            continue
        mp = median(prev)
        mn = median(nxt)
        if abs(mp - mn) < log2 and abs(x[i] - mp) > log3 and abs(x[i] - mn) > log3:
            g[i] = True
    return g


def level_curve(at, x, g):
    """Robust local level: median of log-values within +-1 day, using at
    least 5 and at most 41 neighbouring readings, glitches excluded."""
    n = len(x)
    L = [0.0] * n
    for i in range(n):
        lo = bisect_left(at, at[i] - 1.0)
        hi = bisect_right(at, at[i] + 1.0)
        cand = list(range(lo, hi))
        if len(cand) > 41:
            c_lo = max(lo, i - 20)
            c_hi = min(hi, i + 21)
            cand = list(range(c_lo, c_hi))
        vals = [x[j] for j in cand if not g[j]]
        if len(vals) < 5:
            seen = set(cand)
            d = 1
            while len(vals) < 5 and (i - d >= 0 or i + d < n):
                for j in (i - d, i + d):
                    if 0 <= j < n and not g[j] and j not in seen:
                        seen.add(j)
                        vals.append(x[j])
                d += 1
        L[i] = median(vals) if vals else x[i]
    return L


def classify(ts, vs):
    at, av = split_floor(ts, vs)
    m = len(at)
    if m == 0:
        return "insufficient_data", None
    # Brief rules A and B take precedence regardless of shape.
    if m < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    x = [LOG(v) for v in av]
    g = flag_glitches(x)
    L = level_curve(at, x, g)

    head = [i for i in range(m) if at[i] <= at[0] + 12.0]
    if len(head) < 6:
        head = list(range(min(m, 8)))
    mu0 = median([L[i] for i in head])
    resid = [abs(x[i] - L[i]) for i in range(m) if not g[i]]
    sigma = max(1.4826 * median(resid), 0.02)
    delta = min(max(LOG(1.15), 2.5 * sigma), LOG(1.30))
    th_cross = mu0 + 0.5 * delta
    th_full = mu0 + delta

    def onset_mid(a):
        return 0.5 * (at[a - 1] + at[a])

    def shape_of(seg):
        third = max(1, len(seg) // 3)
        climb = median(seg[-third:]) - median(seg[:third])
        if climb > max(LOG(1.12), 2.5 * sigma):
            return "sustained_rise"
        return "step_stable"

    def spike_test(a, b, pk, pi):
        end = m if b == m - 1 else b + 1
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
        # The level the series settles at after the peak: a low quantile,
        # so a noisy recovery tail does not hide the return.
        settled = sorted(after)[max(0, int(0.4 * len(after)) - 1)]
        if settled - mu0 > 0.55 * (pk - mu0):
            return False
        return True

    def tail_decision(a):
        """An unconfirmable departure at the very end: the brief's rule C,
        else a best-guess shape when the departure is decisively large."""
        elev = [i for i in range(a, m) if not g[i] and x[i] > th_full]
        e = len(elev)
        c_time = at[-1] - 0.5 * (at[a - 1] + at[a])
        earlier = [i for i in range(a - 1) if not g[i] and x[i] > th_full]
        if 2 <= e <= 5 and c_time < 7.0 and len(earlier) < 2:
            # A clear departure only at the very end. (Similar heights
            # earlier would make it a recurring effect, not rule C.)
            return "insufficient_data", None
        seg = L[a:]
        third = max(1, len(seg) // 3)
        if e >= 2 and max(median(seg), median(seg[-third:])) >= mu0 + 1.5 * delta:
            return shape_of(seg), onset_mid(a)
        return None

    def extend_onset(a):
        """If an accepted terminal change first sat on a long stable
        plateau above the old baseline (a recurring operating level),
        the change begins where that plateau ends."""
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
            seg = L[a:]
            third = max(1, len(seg) // 3)
            if median(seg[-third:]) - median(L[a:j + 1]) >= delta:
                return 0.5 * (at[j] + at[j + 1])
        return onset_mid(a)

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
            continue
        terminal = b == m - 1
        seg = L[a:] if terminal else L[a:b + 1]
        pk = max(seg)
        pi = a + seg.index(pk)
        if spike_test(a, b, pk, pi):
            return "spike_recovery", onset_mid(a)
        if not terminal:
            continue
        confirmable = m - a >= 7 and at[-1] - at[a] >= 14.0
        if confirmable:
            third = max(1, len(seg) // 3)
            gate = max(median(seg), median(seg[-third:]))
            if gate >= th_full:
                return shape_of(seg), extend_onset(a)
        verdict = tail_decision(a)
        if verdict is not None:
            return verdict
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.readline())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
