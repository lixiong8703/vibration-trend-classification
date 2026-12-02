"""Vibration trend classification and onset estimation (make.fun program/v1).

Reads each .in file in MAKEFUN_INPUT_DIR (one JSON line with "timestamps" and
"values"), classifies the underlying baseline trend of the active readings and
writes {"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR. Python 3.13 standard library only; deterministic.
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery", "no_change",
          "insufficient_data")
CHANGES = ("sustained_rise", "step_stable", "spike_recovery")

LOG = math.log


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


# ---------------------------------------------------------------- floor split

def floor_split(t, values):
    """Indices of the active readings. Inactive periods log a low floor
    level: a tight low cluster parted from the active values by a clear
    multiplicative gap in the sorted values."""
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i])
    sv = [values[i] for i in order]
    best = None  # (gap_ratio, split_pos)
    for k in range(1, n):
        if sv[k - 1] <= 0:
            continue
        ratio = sv[k] / sv[k - 1]
        if ratio < 1.5:
            continue
        if sv[0] <= 0 or sv[k - 1] / sv[0] > 6.0:
            continue
        if k > 0.95 * n:
            continue
        if k > 0.6 * n and ratio < 2.5:
            continue  # a majority low group needs strong separation
        if best is None or ratio > best[0]:
            best = (ratio, k)
    if best is None:
        return set(range(n))
    _, k = best
    lower = set(order[:k])
    # Prefix guard: a low group that is the whole early series, long and
    # dense enough to be a baseline on its own, with a judgeable series
    # after it, is the first plateau of a step (or a rise's start) rather
    # than a floor -- unless its level is far below the later level (a
    # floor logging before the machine starts) with no silent gap at the
    # boundary. A step across a silent inactive gap keeps its plateau.
    if sorted(lower) == list(range(k)):
        lt = [t[i] for i in range(k)]
        ut = t[k:]
        if (k >= 6 and lt[-1] - lt[0] >= 10.0 and n - k >= 7
                and ut[-1] - ut[0] >= 14.0):
            level_ratio = median(sv[k:]) / median(sv[:k])
            gaps = sorted(t[i + 1] - t[i] for i in range(n - 1))
            med_gap = gaps[len(gaps) // 2] if gaps else 0.0
            boundary_gap = ut[0] - lt[-1]
            silent_gap = boundary_gap >= 5.0 and boundary_gap >= 3.0 * med_gap
            if silent_gap or level_ratio < 6.0:
                return set(range(n))
    return set(range(n)) - lower


# ------------------------------------------------------------------- glitches

def glitch_positions(t, v):
    """Positions (in the given active ordering) of isolated sensor glitches:
    a lone reading far from the local level on both sides. A genuine step
    edge agrees with one side; a glitch with neither. Runs of 2+ are kept."""
    lv = [LOG(x) for x in v]
    out = set()
    for i in range(len(lv)):
        left = lv[max(0, i - 3):i]
        right = lv[i + 1:i + 4]
        devs = []
        if left:
            devs.append(abs(lv[i] - median(left)))
        if right:
            devs.append(abs(lv[i] - median(right)))
        if devs and min(devs) > LOG(3.0):
            out.add(i)
    runs = []
    for i in sorted(out):
        if runs and i == runs[-1][-1] + 1:
            runs[-1].append(i)
        else:
            runs.append([i])
    return {r[0] for r in runs if len(r) == 1}


# ------------------------------------------------------------------ smoothing

def rolling_median(lv, w):
    n = len(lv)
    h = w // 2
    return [median(lv[max(0, i - h):min(n, i + h + 1)]) for i in range(n)]


def first_crossing(levels, thresh, start=0):
    """First index >= start where levels reach thresh and hold (2 of next 3)."""
    n = len(levels)
    for i in range(start, n):
        if levels[i] >= thresh:
            if sum(1 for j in range(i, min(n, i + 3)) if levels[j] >= thresh) >= 2:
                return i
    return None


def walk_back(levels, thresh, k):
    """Departure index walking back from k: the first index of the run
    at/above thresh that contains k, tolerating up to two isolated
    single-reading dips below thresh (noise in the smoothed level)."""
    i = k
    dips = 0
    while i > 0:
        if levels[i - 1] >= thresh:
            i -= 1
        elif dips < 2 and i > 1 and levels[i - 2] >= thresh:
            i -= 2
            dips += 1
        else:
            break
    return i


def percentile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    return s[min(len(s) - 1, int(q * len(s)))]


def scan_split(lc):
    """Change-point scan on log values: the split maximising the CUSUM-style
    separation of segment means. Returns (index, pre_median, post_median)."""
    m = len(lc)
    pre = [0.0]
    for x in lc:
        pre.append(pre[-1] + x)
    best_stat, best_k = None, m // 2
    for k in range(3, m - 2):
        d = (pre[m] - pre[k]) / (m - k) - pre[k] / k
        stat = d * math.sqrt(k * (m - k) / m)
        if best_stat is None or stat > best_stat:
            best_stat, best_k = stat, k
    return best_k, median(lc[:best_k]), median(lc[best_k:])


# ------------------------------------------------------------------ classify

def classify(t, v):
    n = len(t)
    if n == 0:
        return "insufficient_data", None
    act = sorted(floor_split(t, v))
    # Rules A and B take precedence regardless of shape. Active readings
    # include glitches during active periods; floor readings are excluded.
    if len(act) < 15:
        return "insufficient_data", None
    if t[act[-1]] - t[act[0]] < 14.0:
        return "insufficient_data", None
    at = [t[i] for i in act]
    av = [v[i] for i in act]
    gl = glitch_positions(at, av)
    clean = [i for i in range(len(act)) if i not in gl]
    tc = [at[i] for i in clean]
    lc = [LOG(av[i]) for i in clean]
    m = len(tc)
    if m < 8:
        return "no_change", None

    roll = rolling_median(lc, 5)
    head = max(5, m // 5)
    end_level = median(lc[m - head:])
    peak_level = max(roll)
    peak_pos = roll.index(peak_level)

    def onset_at(idx):
        if idx <= 0:
            return tc[0]
        if idx >= m:
            return tc[-1]
        return 0.5 * (tc[idx - 1] + tc[idx])

    def confirm(idx):
        """Brief confirmation gates for a change departing at clean index
        idx. Counts use all active readings (glitches included)."""
        t_on = tc[idx]
        pre = [x for x in at if x < t_on]
        post = [x for x in at if x >= t_on]
        if len(pre) < 6 or (pre and pre[-1] - pre[0] < 10.0):
            return False
        if len(post) < 7 or (post and post[-1] - post[0] < 14.0):
            return False
        return True

    def end_departure(idx):
        """A departure whose elevated readings run to the very end: apply
        rule C, then the ambiguous band; None when it is confirmable.
        idx is the first elevated clean index."""
        t_first_tail = tc[idx]
        pos = 0
        while pos < len(at) and at[pos] < t_first_tail:
            pos += 1
        tail_active = list(range(pos, len(at)))
        tail_clean = [p for p in tail_active if p not in gl]
        if not tail_active or pos == 0:
            return None
        mid = 0.5 * (at[pos - 1] + at[tail_active[0]])
        tail_vals = [av[p] for p in tail_clean] or [av[p] for p in tail_active]
        tail_med = median(tail_vals)
        # Exceptions: a decaying tail (restart transient) or a return to an
        # earlier sustained high regime does not trigger rule C.
        base = math.exp(median(lc[:max(6, (2 * m) // 3)]))
        if (len(tail_vals) >= 3 and tail_vals[-1] < 0.6 * max(tail_vals)
                and tail_vals[-1] < 1.25 * base):
            return "no_change"
        earlier = [av[p] for p in range(pos) if p not in gl]
        if len(earlier) >= 5:
            sustained = max(rolling_median([LOG(x) for x in earlier], 5))
            if math.exp(sustained) >= 0.9 * tail_med:
                return "no_change"
        if 2 <= len(tail_clean) <= 5 and (at[-1] - mid) < 7.0:
            return "insufficient_data"
        if len(tail_clean) == 6:
            return "insufficient_data"
        if len(tail_clean) >= 7 and (at[-1] - at[tail_active[0]]) < 14.0:
            return "insufficient_data"
        return None

    def spike_from(idx, base_level, pk):
        """Validate a spike departing at clean index idx; onset or None."""
        thresh = base_level + 0.40 * (pk - base_level)
        # recovery is judged against the level the series settles at (the
        # end level), not the pre level: a spike may recover only mostly.
        rec_thresh = end_level + 0.35 * (pk - end_level)
        suffix_max = [float("-inf")] * (m + 1)
        for j in range(m - 1, -1, -1):
            suffix_max[j] = max(roll[j], suffix_max[j + 1])
        rec = None
        for j in range(peak_pos, m):
            if roll[j] < rec_thresh and suffix_max[j] < rec_thresh + LOG(1.15):
                rec = j
                break
        if rec is None:
            return None
        elev = [i for i in range(idx, rec) if roll[i] >= thresh]
        if len(elev) < 4 or tc[elev[-1]] - tc[elev[0]] < 2.0:
            return None
        # Recurring operating levels mimic spikes: count separate runs near
        # the peak level before the recovery; a genuine spike has one.
        # Runs separated by under 3 days are one run (a slow decay makes
        # the smoothed level wobble across the threshold).
        hi_thresh = base_level + 0.70 * (pk - base_level)
        runs, last_hi_t = 0, -1e18
        for i in range(idx, rec):
            if roll[i] >= hi_thresh:
                if tc[i] - last_hi_t >= 3.0:
                    runs += 1
                last_hi_t = tc[i]
        if runs > 2:
            return None
        if not confirm(idx):
            return None
        return onset_at(idx)

    k, pre_med, post_med = scan_split(lc)
    shift = post_med - pre_med

    def rise_or_step(k, base_level):
        """Discriminate a sustained rise from a step for a confirmed
        persistent departure at scan index k, and estimate its onset.
        A step concentrates its gain in a short window and then plateaus;
        a rise spreads the gain and keeps growing after 60% of it.
        base_level is the pre-departure level from the first readings
        (the scan's pre median is contaminated by a ramp itself)."""
        gain = end_level - base_level
        # A wider smoothing for the rise quantities: it spans more than a
        # weekly cycle, so cycles and noise stop breaking the walk-back and
        # flattening the ramp fit. The step branch keeps the narrow roll.
        roll9 = rolling_median(lc, 9) if m >= 12 else roll
        d08 = walk_back(roll9, base_level + 0.08 * gain, k)
        idx60 = None
        for j in range(d08, m):
            if roll9[j] >= base_level + 0.60 * gain:
                idx60 = j
                break
        is_rise = False
        if idx60 is not None:
            span = tc[-1] - tc[d08]
            conc = (tc[idx60] - tc[d08]) / span if span > 0 else 0.0
            level60 = median(roll9[idx60:idx60 + 5])
            if conc >= 0.35 or (end_level - level60) >= LOG(1.45):
                is_rise = True
        if not is_rise:
            idx = walk_back(roll, base_level + 0.35 * gain, k)
            return "step_stable", onset_at(idx)
        # Rise onset: intersect the ramp with the pre level, the ramp's
        # slope taken between its 30% and 70% gain crossings (a local slope,
        # robust to the ramp's curvature and to top-end wobble). The result
        # is trusted when it roughly agrees with the walk-back estimate.
        a = b = None
        for j in range(d08, m):
            if a is None and roll9[j] >= base_level + 0.30 * gain:
                a = j
            if roll9[j] >= base_level + 0.70 * gain:
                b = j
                break
        w = onset_at(d08)
        if a is not None and b is not None and b > a and tc[b] > tc[a]:
            ra = median(roll9[max(0, a - 2):a + 3])
            rb = median(roll9[max(0, b - 2):b + 3])
            slope = (rb - ra) / (tc[b] - tc[a])
            if slope > 1e-9:
                t_on = tc[a] - (ra - base_level) / slope
                if tc[d08] - 12.0 <= t_on <= tc[b] and abs(t_on - w) <= 8.0:
                    return "sustained_rise", t_on
        return "sustained_rise", w

    # ---- a persistent departure found by the scan (step / rise / spike)
    if shift >= LOG(1.18):
        if peak_level - end_level >= LOG(1.35):
            on = spike_from(k, pre_med, peak_level)
            if on is not None:
                return "spike_recovery", on
        if not confirm(k):
            lab = end_departure(k)
            if lab is not None:
                return lab, None
            return "insufficient_data", None
        base0 = percentile(lc[:k], 0.40)
        return rise_or_step(k, base0)

    # ---- a gain visible only end-to-start (a gentle rise the scan dilutes)
    start_level = median(lc[:head])
    gain_end = end_level - start_level
    if gain_end >= LOG(1.25):
        idx = first_crossing(roll, start_level + 0.30 * gain_end)
        if idx is not None and confirm(idx):
            base0 = percentile(lc[:idx], 0.40)
            return rise_or_step(idx, base0)

    # ---- an elevation that recovers, too weak in the scan (spike)
    if peak_level - start_level >= LOG(1.5) and gain_end <= LOG(1.45):
        thresh = start_level + 0.40 * (peak_level - start_level)
        idx = first_crossing(roll, thresh)
        if idx is not None and peak_pos > idx:
            on = spike_from(idx, start_level, peak_level)
            if on is not None:
                return "spike_recovery", on

    # ---- only a possible tail departure remains (rule C check). The tail
    # is counted in raw clean readings: a 2-reading tail is invisible to a
    # rolling median but is exactly what rule C counts.
    base_level = median(lc[:max(6, (2 * m) // 3)])
    tail_thresh = base_level + LOG(1.35)
    idx = None
    for i in range(m - 1, -1, -1):
        if lc[i] >= tail_thresh:
            idx = i
        else:
            break
    if idx is not None and idx > 0:
        if (m - idx) <= 6 or tc[-1] - tc[idx] < 14.0:
            lab = end_departure(idx)
            if lab is not None:
                return lab, None
    return "no_change", None


# ------------------------------------------------------------------------ io

def solve(t, v):
    try:
        label, onset = classify(t, v)
    except Exception:
        label, onset = "insufficient_data", None
    if label in CHANGES:
        if onset is None or not math.isfinite(onset):
            onset = t[0] if t else 0.0
        onset = min(max(onset, t[0]), t[-1])
        return {"label": label, "onset_time": round(float(onset), 4)}
    return {"label": label, "onset_time": None}


def main(argv):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = []
    if len(argv) > 1 and argv[1].endswith(".in") and os.path.isfile(argv[1]):
        files = [argv[1]]
    elif os.path.isdir(in_dir):
        files = [os.path.join(in_dir, f) for f in sorted(os.listdir(in_dir))
                 if f.endswith(".in")]
    os.makedirs(out_dir, exist_ok=True)
    for path in files:
        stem = os.path.basename(path)[:-3]
        with open(path, "r", encoding="utf-8") as fh:
            data = json.loads(fh.read())
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        ans = solve(t, v)
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(ans) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
