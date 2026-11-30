#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per case from MAKEFUN_INPUT_DIR (*.in) and writes
one UTF-8 JSON line per case to MAKEFUN_OUTPUT_DIR (*.out), same stem.
Python 3.13 standard library only.

Pipeline (all work in log space, amplitudes are multiplicative):
  1. Floor detection: inactive periods log tight low floor readings that are
     interleaved in time with active readings. The lowest value cluster that
     is tight, well below the rest, and time-interleaved with the rest is
     the floor and is excluded from every later step.
  2. Glitch removal: an isolated reading far from both its left and its
     right neighbours (which agree with each other) is a sensor glitch.
     Glitches still count as active readings for the count/span rules.
  3. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, means insufficient_data regardless of shape.
  4. Change search: a mean-shift (CUSUM) scan over the active log series
     finds the best split that meets the confirmed-change support
     (>=6 readings spanning >=10 days before, >=7 spanning >=14 days
     after). A peak scan backs it up for short spikes the mean shift
     would dilute. The post-onset shape then decides the label:
     recovery toward baseline -> spike_recovery, flat new level ->
     step_stable, still climbing at the end -> sustained_rise.
  5. Tail rule C: with no confirmed change, a clear upward departure
     confined to the last 2-5 elevated readings is insufficient_data
     when the last active time is under 7 days past the midpoint
     between the last pre-departure reading and the first elevated one.
  6. Otherwise no_change. Onset is the midpoint between the last
     pre-change and first post-change active readings, after walking
     the change back to where the series first departs the baseline.
"""

import json
import math
import os
from bisect import insort

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")
CHANGES = ("sustained_rise", "step_stable", "spike_recovery")

# --- tunables (calibrated on the kit's 8 public examples) ---
LOG_FLOOR_GAP = 1.45       # min multiplicative gap to split floor from active
LOG_STEP_MIN = 0.15        # min log mean shift for a confirmed change
Z_MIN = 3.5                # min CUSUM z for a confirmed change
GLITCH_LOG = 0.79          # log deviation that marks an isolated glitch
WALK_LOG = 0.10            # log elevation that marks the departure start
TAIL_LOG = 0.30            # log elevation that marks a clear tail departure
SPIKE_PEAK_LOG = 0.40      # min log peak above baseline for a spike
RECOVERY_FRAC = 0.5        # min fraction of the excursion recovered
RISE_RATIO = 1.35          # min end/early-post ratio for a rise


def _median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def _percentile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    i = min(len(s) - 1, max(0, int(q * len(s))))
    return s[i]


def detect_floor(ts, vs):
    """Return a boolean list: True where the reading is a low floor reading.

    The floor is the lowest value cluster when it is tight (max/min <= 3),
    far below the rest (median ratio >= 3), and time-interleaved with the
    rest (some floor reading after the first active time and some before
    the last active time). A very large gap (>= 4x) with a large median
    ratio (>= 8) also qualifies without tightness. The lowest qualifying
    split wins; a genuine pre-change cluster of a step is not interleaved
    with the post-change readings, so it is never taken for the floor.
    """
    n = len(vs)
    is_floor = [False] * n
    if n < 4:
        return is_floor
    order = sorted(range(n), key=lambda i: vs[i])
    s = [vs[i] for i in order]
    st = [ts[i] for i in order]
    for j in range(1, n - 1):
        if j + 1 > 0.9 * n:
            break
        lo, hi = s[j], s[j + 1]
        if lo <= 0 or hi <= 0:
            continue
        gap = hi / lo
        if gap < LOG_FLOOR_GAP:
            continue
        lower = s[:j + 1]
        upper = s[j + 1:]
        med_lo = _median(lower)
        med_hi = _median(upper)
        if med_lo <= 0 or med_hi / med_lo < 3.0:
            continue
        t_lo = st[:j + 1]
        t_hi = st[j + 1:]
        interleaved = max(t_lo) > min(t_hi) and min(t_lo) < max(t_hi)
        tight = lower[-1] / lower[0] <= 3.0
        if interleaved and (tight or (gap >= 4.0 and med_hi / med_lo >= 8.0)):
            cut = s[j]
            return [v <= cut for v in vs]
        # Fallback for a floor that never interleaves (e.g. all floor
        # readings before a short active burst at the end): only when
        # the cluster is tiny in absolute terms, so a genuine low
        # baseline is never mistaken for a floor.
        if (not interleaved and gap >= 4.0 and med_hi / med_lo >= 8.0
                and lower[-1] <= 0.12 and lower[-1] / lower[0] <= 3.5):
            cut = s[j]
            return [v <= cut for v in vs]
    return is_floor


def detect_glitches(ts, ys):
    """Flag isolated readings whose left and right neighbours agree with
    each other but not with the reading. Neighbours are by index."""
    n = len(ys)
    bad = [False] * n
    for i in range(n):
        left = [ys[k] for k in range(max(0, i - 4), i)]
        right = [ys[k] for k in range(i + 1, min(n, i + 5))]
        if len(left) < 2 or len(right) < 2:
            neigh = left + right
            if len(neigh) < 3:
                continue
            m = _median(neigh)
            close = sum(1 for x in neigh if abs(x - m) <= 0.35)
            if close >= 3 and abs(ys[i] - m) > GLITCH_LOG:
                bad[i] = True
            continue
        ml, mr = _median(left), _median(right)
        if abs(ml - mr) > 0.35:
            continue  # neighbours disagree: a transition, not a glitch
        m = 0.5 * (ml + mr)
        if abs(ys[i] - m) > GLITCH_LOG:
            bad[i] = True
    return bad


def _rolling_median(ys, w=7):
    """Centered rolling median, window w readings."""
    n = len(ys)
    out = [0.0] * n
    half = w // 2
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out[i] = _median(ys[lo:hi])
    return out


def _cusum_best(ts, ys):
    """Best upward mean shift split. Returns (z, k, pre_mean, post_mean)
    or None. Split k means post starts at index k."""
    n = len(ys)
    px = [0.0] * (n + 1)
    px2 = [0.0] * (n + 1)
    for i, y in enumerate(ys):
        px[i + 1] = px[i] + y
        px2[i + 1] = px2[i] + y * y
    mean = px[n] / n
    var = max(px2[n] / n - mean * mean, 1e-12)
    best = None
    for k in range(6, n - 6):
        npre, npost = k, n - k
        if npost < 7:
            continue
        if ts[k - 1] - ts[0] < 10.0:
            continue
        if ts[-1] - ts[k] < 14.0:
            continue
        mpre = px[k] / k
        mpost = (px[n] - px[k]) / npost
        d = mpost - mpre
        if d < LOG_STEP_MIN:
            continue
        z = d / math.sqrt(var * (1.0 / k + 1.0 / npost))
        if z < Z_MIN:
            continue
        if best is None or z > best[0]:
            best = (z, k, mpre, mpost)
    if best is None:
        return None
    z, k, mpre, mpost = best
    # validate with medians: the shift must survive a robust look
    if _median(ys[k:]) - _median(ys[:k]) < 0.12:
        return None
    return best


def _refine_onset(ts, ys, k, base, walk_log=WALK_LOG):
    """Walk the change back to where the series first departs the
    baseline: the first index whose centred 7-window median exceeds
    base + walk_log and stays elevated (up to 2 dipping windows
    tolerated). Returns (onset_time, first_elevated_index). Sharp
    departures (spikes) use a higher walk_log so noise before the
    jump does not drag the onset back."""

    rm = _rolling_median(ys)
    j = k
    gap = 0
    first_elev = k
    while j > 0:
        if rm[j - 1] > base + walk_log:
            first_elev = j - 1
            gap = 0
            j -= 1
        else:
            gap += 1
            if gap >= 3:
                break
            j -= 1
    if first_elev <= 0:
        return ts[0], 0
    return 0.5 * (ts[first_elev - 1] + ts[first_elev]), first_elev


def _shape(ts, ys, k, base):
    """Classify the post-onset shape. Returns a label or None."""
    post_y = ys[k:]
    post_t = ts[k:]
    m = len(post_y)
    if m < 7:
        return None
    end = _median(post_y[-10:])
    rm = _rolling_median(post_y)
    peak = max(rm)
    if peak - base >= SPIKE_PEAK_LOG and peak - end >= 0.25:
        rec = (peak - end) / (peak - base) if peak > base else 0.0
        if rec >= RECOVERY_FRAC:
            return "spike_recovery"
    if end - base < 0.15:
        return None
    # still climbing at the end? Compare the end level with the level
    # just after onset: a rise ends far above where it started, a step
    # settles near its plateau.
    q = max(1, m // 4)
    early_post = _median(post_y[:q])
    if math.exp(end) / math.exp(early_post) >= RISE_RATIO:
        return "sustained_rise"
    # last-half log slope: only trusted with enough readings, so a
    # short post segment's noise cannot fake a climb.
    half = [(t, y) for t, y in zip(post_t, post_y)
            if t >= post_t[0] + 0.5 * (post_t[-1] - post_t[0])]
    if len(half) >= 10:
        n = len(half)
        mt = sum(a for a, _ in half) / n
        my = sum(b for _, b in half) / n
        den = sum((a - mt) ** 2 for a, _ in half)
        if den > 0:
            slope = sum((a - mt) * (b - my) for a, b in half) / den
            if slope * (half[-1][0] - half[0][0]) >= 0.20:
                return "sustained_rise"
    return "step_stable"


def _spike_scan(ts, ys):
    """Look for a short elevation that peaks and recovers. The peak is
    found on the rolling median, then the elevation is expanded over
    the raw readings around it. Returns (onset_index, base) or None."""
    n = len(ys)
    if n < 21:
        return None
    base = _percentile(ys, 0.30)
    rm = _rolling_median(ys)
    p = max(range(n), key=lambda i: rm[i])
    if rm[p] - base < SPIKE_PEAK_LOG:
        return None
    # expand the elevation over raw readings around the peak
    a = p
    below = 0
    while a > 0:
        if ys[a - 1] > base + 0.15:
            a -= 1
            below = 0
        else:
            below += 1
            if below >= 3:
                break
            a -= 1
    b = p
    below = 0
    while b < n - 1:
        if ys[b + 1] > base + 0.15:
            b += 1
            below = 0
        else:
            below += 1
            if below >= 3:
                break
            b += 1
    elev = [k for k in range(a, b + 1) if ys[k] > base + 0.20]
    # keep the contiguous run of elevated readings that holds the
    # peak: a noise run elsewhere in the series must not stand in
    # for the spike. Runs tolerate up to 7-day gaps, because floor
    # readings in a row leave such gaps in the active series.
    if elev:
        runs = [[elev[0]]]
        for k in elev[1:]:
            if ts[k] - ts[runs[-1][-1]] <= 7.0:
                runs[-1].append(k)
            else:
                runs.append([k])
        holding = [r for r in runs if r[0] <= p <= r[-1]]
        if holding:
            elev = holding[0]
        else:
            elev = min(runs, key=lambda r: min(abs(k - p) for k in r))
    if len(elev) < 7 or ts[elev[-1]] - ts[elev[0]] < 7.0:
        return None
    if _median([ys[k] for k in elev]) - base < 0.30:
        return None
    after = [k for k in range(elev[-1] + 1, n)]
    if len(after) < 7 or ts[after[-1]] - ts[after[0]] < 7.0:
        return None
    if abs(_median([ys[k] for k in after[-10:]]) - base) > 0.30:
        return None
    return (a, base, p)


def _spike_onset(ts, ys, peak_idx, base):
    """Onset of a spike: walk back from the peak while readings stay
    clearly elevated. A dipping reading is skipped only when the two
    readings before it are elevated too, so one noisy baseline
    reading just before the spike cannot drag the onset back."""
    j = peak_idx
    while j > 0:
        if ys[j - 1] > base + 0.25:
            j -= 1
        else:
            nxt = [ys[m] for m in range(max(0, j - 3), j - 1)]
            if len(nxt) >= 2 and all(x > base + 0.25 for x in nxt):
                j -= 1
            else:
                break
    if j <= 0:
        return ts[0]
    return 0.5 * (ts[j - 1] + ts[j])


def classify(ts, vs):
    """Return (label, onset_time or None)."""
    n = len(ts)
    if n < 4:
        return ("insufficient_data", None)
    floor = detect_floor(ts, vs)
    at, ay = [], []          # active timestamps / log values (glitches in)
    for t, v, f in zip(ts, vs, floor):
        if not f and v > 0:
            at.append(t)
            ay.append(math.log(v))
    na = len(at)
    # Rule A: fewer than 15 active readings (glitches count, floor does not)
    if na < 15:
        return ("insufficient_data", None)
    # Rule B: active span under 14 days (glitch timestamps count)
    if at[-1] - at[0] < 14.0:
        return ("insufficient_data", None)
    glitch = detect_glitches(at, ay)
    ct = [t for t, g in zip(at, glitch) if not g]
    cy = [y for y, g in zip(ay, glitch) if not g]
    # 1) confirmed change via CUSUM
    best = _cusum_best(ct, cy)
    if best is not None:
        _, k, _, _ = best
        base = _median(cy[:k])
        onset, first_elev = _refine_onset(ct, cy, k, base)
        # shape is judged from the first reading that is actually
        # elevated, not from the walk-back index (which can sit in a
        # gap or in the slow foot of a rise)
        shape_start = k
        j_raw = None
        for j in range(max(0, first_elev - 2), k + 1):
            if cy[j] > base + 0.15:
                nxt = [cy[m] for m in range(j + 1, min(len(cy), j + 4))]
                if sum(1 for x in nxt if x > base + 0.10) >= 2:
                    j_raw = j
                    break
        if j_raw is not None:
            shape_start = j_raw
        # a change across a long gap: the onset is the gap midpoint,
        # not where the walk-back stopped before the gap
        if (j_raw is not None and j_raw > 0
                and ct[j_raw] - ct[j_raw - 1] > 8.0
                and onset < ct[j_raw - 1]):
            onset = 0.5 * (ct[j_raw - 1] + ct[j_raw])
        label = _shape(ct, cy, shape_start, base)
        if label is not None:
            if label == "spike_recovery":
                rm = _rolling_median(cy)
                p = max(range(shape_start, len(cy)),
                        key=lambda i: rm[i])
                onset = _spike_onset(ct, cy, p, base)
            return (label, round(onset, 4))
    # 2) short spike the mean shift would dilute
    spike = _spike_scan(ct, cy)
    if spike is not None:
        _, base, peak_idx = spike
        onset = _spike_onset(ct, cy, peak_idx, base)
        return ("spike_recovery", round(onset, 4))
    # 3) tail rule C / end rise
    base = _median(cy)
    c = 0
    for y in reversed(cy):
        if y > base + TAIL_LOG:
            c += 1
        else:
            break
    if c >= 2:
        first = len(cy) - c
        t_first = ct[first]
        t_pre = ct[first - 1] if first > 0 else ct[0]
        mid = 0.5 * (t_pre + t_first)
        # a return to an earlier high regime does not trigger C
        early = _median(cy[:max(1, len(cy) // 4)])
        tail_med = _median(cy[-c:])
        if abs(early - tail_med) > 0.2:
            if at[-1] - mid < 7.0:
                return ("insufficient_data", None)
            if c <= 5:
                return ("sustained_rise", round(mid, 4))
            if ct[-1] - t_first >= 14.0:
                return ("sustained_rise", round(mid, 4))
            return ("insufficient_data", None)
    return ("no_change", None)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            case = json.load(fh)
        ts = [float(x) for x in case["timestamps"]]
        vs = [float(x) for x in case["values"]]
        label, onset = classify(ts, vs)
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
