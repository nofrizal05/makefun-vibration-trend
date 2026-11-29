#!/usr/bin/env python3
"""Classify a vibration series and estimate the onset of any change.

Reads one JSON line {"timestamps": [...], "values": [...]} from a .in file in
MAKEFUN_INPUT_DIR and writes {"label": ..., "onset_time": ...} to the matching
.out file in MAKEFUN_OUTPUT_DIR. Python 3.13 standard library only.

Method (all analysis in log10 space, robust to cycles / heavy tails):
  1. Split off low "floor" readings logged while the machine is inactive:
     the lowest log-gap >= 0.15 whose lower side is far below the upper
     median and whose times overlap the upper side's times (so a low active
     regime before a step is never mistaken for floor).
  2. Drop isolated glitches (a reading far from neighbours that agree).
  3. Rules A/B: <15 active readings, or active span <14 days -> insufficient.
  4. Aggregate clean active readings into blocks (~6-10 readings each) and
     search 1-split (step/rise) and 2-split (spike) piecewise models by SSE.
  5. Classify: spike (elevated middle, recovered ends), sustained rise
     (post-change level keeps climbing), step (new flat plateau), else
     rule C (2-5 elevated tail readings at the very end) or no_change.
"""
import json
import math
import os

LOG = math.log10


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def floor_split(ts, ys):
    """Return a log-value threshold; readings below it are floor (inactive).

    Takes the lowest log-gap >= 0.15 whose lower side's median is far below
    the upper side's median, and whose times overlap the upper side's times.
    Returns None when there is no floor cluster.
    """
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    s = [ys[i] for i in order]
    n = len(s)
    hi = max(3, int(0.9 * n))
    for k in range(3, hi):
        if s[k] - s[k - 1] < 0.15:
            continue
        lo_idx = order[:k]
        hi_idx = order[k:]
        if median([ys[i] for i in lo_idx]) > \
                median([ys[i] for i in hi_idx]) + LOG(0.3):
            continue
        # the lower side must overlap the upper side in time: a genuine
        # floor recurs while the machine is active; a low regime that ends
        # exactly where the upper regime begins is a step, not a floor.
        # Exception: a lower side 10x or more below the readings just
        # above the gap is a floor even with no time overlap (an
        # inactive-then-active series). Compare against the next cluster,
        # not the whole upper side: in a series whose floor drifts up in
        # steps (0.03, then 0.05, then 0.15 before the active 1.0), the
        # upper median is dominated by the high cluster, so comparing
        # against it would wrongly peel only the lowest floor step and
        # count the higher floor steps as active.
        lo_med = median([ys[i] for i in lo_idx])
        nxt_med = median([ys[i] for i in order[k:min(n, k + 5)]])
        if max(ts[i] for i in lo_idx) <= min(ts[i] for i in hi_idx) + 1.0 \
                and lo_med > nxt_med + LOG(0.1):
            continue
        return 0.5 * (s[k - 1] + s[k])
    return None


def remove_glitches(ts, ys):
    """Drop isolated readings far from neighbours that agree with each other.

    Returns a boolean keep-mask. Glitches still count as active readings for
    rules A/B/C; they are only excluded from level/change analysis.
    """
    n = len(ys)
    keep = [True] * n
    for i in range(n):
        before = ys[max(0, i - 3):i]
        after = ys[i + 1:i + 4]
        if len(before) >= 2 and len(after) >= 2:
            mb, ma = median(before), median(after)
            if abs(mb - ma) <= 0.3 and abs(ys[i] - 0.5 * (mb + ma)) > 0.5:
                keep[i] = False
        elif len(before) >= 2:
            if abs(ys[i] - median(before)) > 0.6:
                keep[i] = False
        elif len(after) >= 2:
            if abs(ys[i] - median(after)) > 0.6:
                keep[i] = False
    return keep


def make_blocks(ts, ys, target=6):
    """Aggregate readings into blocks; each block: (t0, t1, level, count)."""
    blocks = []
    i = 0
    n = len(ts)
    while i < n:
        j = i + 1
        while j < n and (j - i < target or ts[j - 1] - ts[i] < 4.0) \
                and j - i < 12 and ts[j - 1] - ts[i] < 12.0:
            j += 1
        blocks.append((ts[i], ts[j - 1], median(ys[i:j]), j - i))
        i = j
    return blocks


def seg_sse(prefix, prefix2, a, b):
    """SSE of block levels[a:b] around their mean, via prefix sums."""
    n = b - a
    if n <= 0:
        return 0.0
    s = prefix[b] - prefix[a]
    s2 = prefix2[b] - prefix2[a]
    v = s2 - s * s / n
    return v if v > 0.0 else 0.0


def theil_sen_slope(ts, ys):
    """Robust slope (median pairwise slope), subsampled for large inputs."""
    n = len(ts)
    if n < 4:
        return 0.0
    step = max(1, n // 120)
    xs = ts[::step]
    yv = ys[::step]
    m = len(xs)
    slopes = []
    for i in range(m):
        for j in range(i + 1, m):
            if xs[j] > xs[i]:
                slopes.append((yv[j] - yv[i]) / (xs[j] - xs[i]))
    return median(slopes) if slopes else 0.0


def classify(ts, vs):
    n = len(ts)
    ys = [LOG(v) if v > 0 else -9.0 for v in vs]
    thr = floor_split(ts, ys)
    active = [i for i in range(n) if thr is None or ys[i] >= thr]
    # Rule A: fewer than 15 active readings (glitches count).
    if len(active) < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if ts[active[-1]] - ts[active[0]] < 14.0:
        return "insufficient_data", None

    ats = [ts[i] for i in active]
    ays = [ys[i] for i in active]
    keep = remove_glitches(ats, ays)
    ct = [t for t, k in zip(ats, keep) if k]
    cy = [y for y, k in zip(ays, keep) if k]
    if len(ct) < 10 or ct[-1] - ct[0] < 14.0:
        return "insufficient_data", None

    target = 6 if len(ct) <= 900 else max(6, len(ct) // 150)
    blocks = make_blocks(ct, cy, target)
    B = len(blocks)
    lv = [b[2] for b in blocks]
    pre = [0.0]
    pre2 = [0.0]
    cnt = [0]
    for b in blocks:
        pre.append(pre[-1] + b[2])
        pre2.append(pre2[-1] + b[2] * b[2])
        cnt.append(cnt[-1] + b[3])
    sse0 = seg_sse(pre, pre2, 0, B)

    def span_ok(a, b, min_n, min_span):
        return cnt[b] - cnt[a] >= min_n and blocks[b - 1][1] - blocks[a][0] >= min_span

    # ---- best single split (step / rise) ----
    best1 = None  # (sse, s, med_pre, med_post)
    for s in range(1, B):
        if not span_ok(0, s, 6, 10.0) or not span_ok(s, B, 7, 14.0):
            continue
        c = seg_sse(pre, pre2, 0, s) + seg_sse(pre, pre2, s, B)
        if best1 is None or c < best1[0]:
            best1 = (c, s, median(lv[:s]), median(lv[s:]))

    # ---- best two splits (spike) ----
    best2 = None  # (sse, s1, s2, med_pre, med_mid, med_post)
    for s1 in range(1, B - 1):
        if not span_ok(0, s1, 6, 10.0):
            continue
        for s2 in range(s1 + 1, B):
            if not span_ok(s1, s2, 3, 2.0) or not span_ok(s2, B, 3, 2.0):
                continue
            if not span_ok(s1, B, 7, 14.0):
                continue
            c = (seg_sse(pre, pre2, 0, s1) + seg_sse(pre, pre2, s1, s2)
                 + seg_sse(pre, pre2, s2, B))
            if best2 is None or c < best2[0]:
                best2 = (c, s1, s2, median(lv[:s1]), median(lv[s1:s2]),
                         median(lv[s2:]))

    def onset_between(i):
        """Onset between clean readings i-1 and i (midpoint of the gap)."""
        if i <= 0:
            return ct[0]
        if i >= len(ct):
            return ct[-1]
        return 0.5 * (ct[i - 1] + ct[i])

    def first_sustained(thr_y, lo_idx, hi_idx):
        """First index in [lo_idx, hi_idx) whose value is >= thr_y and stays
        there: at least 4 of the next 6 readings >= thr_y with median >= thr_y.
        """
        for i in range(lo_idx, min(hi_idx, len(ct))):
            if cy[i] < thr_y:
                continue
            nxt = cy[i + 1:i + 7]
            if len(nxt) >= 3 and sum(1 for y in nxt if y >= thr_y) >= 4 \
                    and median(nxt) >= thr_y:
                return i
            if len(nxt) < 3 and i >= len(ct) - 2:
                return i
        return None

    # ---- spike? elevated middle, recovered ends ----
    if best2 is not None:
        c2, s1, s2, mpre, mmid, mpost = best2
        if (mmid - mpre >= 0.19 and mmid - mpost >= 0.11
                and abs(mpost - mpre) <= 0.13
                and (best1 is None or c2 <= 0.9 * best1[0])):
            k = sum(b[3] for b in blocks[:s1])
            mid_y = mpre + 0.5 * (mmid - mpre)
            j = first_sustained(mid_y, max(0, k - 4), k + 8)
            return "spike_recovery", onset_between(j if j is not None else k)

    # ---- step / sustained rise? ----
    if best1 is not None:
        c1, s, mpre, mpost = best1
        jump = mpost - mpre
        if jump >= 0.08 and c1 <= 0.8 * sse0:
            # a return to an earlier high regime is not a new step: some
            # sustained earlier run of blocks must sit at the post level
            # and clearly above the immediate pre-change level
            earlier = False
            for a in range(0, s - 1):
                if span_ok(a, a + 2, 7, 10.0):
                    wmed = median(lv[a:a + 2])
                    if abs(wmed - mpost) <= 0.04 and wmed - mpre >= 0.08:
                        earlier = True
                        break
            if not earlier:
                post_lv = lv[s:]
                half = max(1, len(post_lv) // 2)
                early = median(post_lv[:half])
                late = median(post_lv[-half:])
                k = sum(b[3] for b in blocks[:s])
                # the post-change level keeps climbing: block medians, or a
                # robust slope over the post-change readings
                post_slope = theil_sen_slope(ct[k:], cy[k:])
                post_rise = post_slope * (ct[-1] - ct[k]) if len(ct) > k else 0.0
                if late - early >= 0.16 or post_rise >= 0.12:
                    # sustained rise: refine onset against the early baseline
                    t0, t1 = ct[0], ct[-1]
                    eidx = [i for i in range(len(ct))
                            if ct[i] <= t0 + 0.2 * (t1 - t0)]
                    if len(eidx) < 6:
                        eidx = list(range(min(6, len(ct))))
                    base = median([cy[i] for i in eidx])
                    p90 = sorted(cy[i] for i in eidx)[int(0.9 * len(eidx))]
                    thr_y = max(base + LOG(1.25), p90 + LOG(1.15))
                    j = first_sustained(thr_y, 0, k + 6)
                    return "sustained_rise", onset_between(
                        j if j is not None else k)
                # step: first reading reaching the midpoint level, sustained
                mid_y = 0.5 * (mpre + mpost)
                j = first_sustained(mid_y, max(0, k - 4), k + 8)
                if j is None:  # fall back to a looser sustained check
                    for i in range(max(0, k - 4), min(len(ct), k + 8)):
                        if cy[i] >= mid_y:
                            j = i
                            break
                if j is not None:
                    # walk back to where the ramp first left the pre level
                    # (a slow ramp crosses the midpoint days after it starts)
                    pre_sorted = sorted(cy[:k]) if k > 0 else [mpre]
                    walk_thr = max(mpre + 0.03,
                                   pre_sorted[int(0.9 * len(pre_sorted))])
                    j0 = j
                    while j > 0 and ct[j0] - ct[j - 1] <= 3.0 \
                            and cy[j - 1] > walk_thr:
                        j -= 1
                return "step_stable", onset_between(j if j is not None else k)

    # ---- rule C: a clear upward departure only at the very end ----
    for k in (5, 4, 3, 2):
        if len(ct) < k + 5:
            continue
        tail = cy[-k:]
        prew = cy[-k - 10:-k] if len(cy) >= k + 10 else cy[:-k]
        if len(prew) < 5:
            continue
        pm = median(prew)
        if median(tail) >= pm + 0.13 and \
                sum(1 for y in tail if y >= pm + 0.08) >= k - 1:
            t_first_tail = ct[-k]
            # not a return to an earlier high regime: only windows of
            # blocks that end before the tail starts may match it
            ret = False
            for a in range(0, max(0, B - 2)):
                if blocks[a + 1][1] >= t_first_tail:
                    break
                if abs(median(lv[a:a + 2]) - median(tail)) <= 0.08:
                    ret = True
                    break
            if ret:
                continue
            t_pre_last = max([t for t in ats if t < t_first_tail],
                             default=ats[0])
            mid = 0.5 * (t_pre_last + t_first_tail)
            if ats[-1] - mid < 7.0:
                return "insufficient_data", None

    return "no_change", None


def process_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.loads(f.readline())
    ts = data["timestamps"]
    vs = data["values"]
    try:
        label, onset = classify(ts, vs)
    except Exception:
        label, onset = "no_change", None
    if label not in ("sustained_rise", "step_stable", "spike_recovery"):
        onset = None
    elif onset is None:
        onset = float(ts[len(ts) // 2])
    onset = None if onset is None else round(float(onset), 4)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        process_file(os.path.join(in_dir, name),
                     os.path.join(out_dir, stem + ".out"))


if __name__ == "__main__":
    main()
