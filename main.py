import json
import math
import os


def median(a):
    b = sorted(a)
    n = len(b)
    if n == 0:
        return 0.0
    return b[n // 2] if n % 2 else 0.5 * (b[n // 2 - 1] + b[n // 2])


def floor_split(ts, vs):
    """Return a cutoff: values <= cutoff are low inactive-floor readings.
    A split is accepted only if it cannot be the step itself: either the
    gap is huge with the low side far below the high side, or the low
    readings are interleaved in time with the high ones (a step's low
    level never recurs after the step). The low side must also be free
    of a large internal gap (it is one cluster, not floor+baseline)."""
    s = sorted(vs)
    n = len(s)
    if n < 6:
        return None
    order = sorted(range(n - 1), key=lambda i: s[i + 1] / s[i] if s[i] > 0 else 1.0,
                   reverse=True)
    for i in order:
        if s[i] <= 0:
            continue
        r = s[i + 1] / s[i]
        if r < 1.45:
            break
        lo = s[:i + 1]
        hi = s[i + 1:]
        if len(lo) < 2 or len(hi) < 2 or len(lo) > 0.6 * n:
            continue
        if median(lo) > 0.4 * median(hi):
            continue
        # the low side must be one cluster, not floor+baseline: reject
        # only if a large internal gap splits it into two substantial
        # parts (a lone glitched reading on one side does not count)
        bad = False
        for j in range(len(lo) - 1):
            if lo[j] > 0 and lo[j + 1] / lo[j] >= 2.5:
                if min(j + 1, len(lo) - j - 1) >= 3:
                    bad = True
                    break
        if bad:
            continue
        cut = s[i]
        t_lo = sorted(t for t, v in zip(ts, vs) if v <= cut)
        t_hi = sorted(t for t, v in zip(ts, vs) if v > cut)
        span = ts[-1] - ts[0]
        # percentile overlap: a step's low level never recurs, so its
        # overlap is ~0 even if one glitch reading lands on the wrong
        # side (min/max overlap would be fooled by that single point)
        lo10 = t_lo[len(t_lo) // 10]
        lo90 = t_lo[(9 * len(t_lo)) // 10]
        hi10 = t_hi[len(t_hi) // 10]
        hi90 = t_hi[(9 * len(t_hi)) // 10]
        overlap = min(lo90, hi90) - max(lo10, hi10)
        interleaved = overlap > 0.25 * span
        if r >= 3.5 and median(lo) < 0.15 * median(hi):
            return cut
        if interleaved and (r >= 2.0 or
                            (len(lo) >= 3 and lo[-1] / lo[0] <= 2.2)):
            return cut
    return None


def deglitch(ts, vs):
    """Drop isolated readings far from both neighbours (sensor glitches).
    A run of >=2 adjacent readings anomalous in the same direction is
    kept: a real departure at the tail, not a glitch."""
    n = len(vs)
    anom = [0] * n  # +1 high, -1 low, 0 normal
    for i in range(n):
        nb = [vs[j] for j in range(max(0, i - 3), min(n, i + 4)) if j != i]
        if len(nb) < 2:
            continue
        m = median(nb)
        if m <= 0:
            continue
        if vs[i] > 3.5 * m:
            anom[i] = 1
        elif vs[i] < m / 3.5:
            anom[i] = -1
    keep = [True] * n
    for i in range(n):
        if anom[i] == 0:
            continue
        # keep if an adjacent reading is anomalous in the same direction
        adj = (i > 0 and anom[i - 1] == anom[i]) or \
              (i < n - 1 and anom[i + 1] == anom[i])
        if not adj:
            keep[i] = False
    return [t for t, k in zip(ts, keep) if k], [v for v, k in zip(vs, keep) if k]


def noise_sigma(ly):
    d = [abs(ly[i + 1] - ly[i]) for i in range(len(ly) - 1)]
    if not d:
        return 0.1
    s = 1.4826 * median(d) / math.sqrt(2.0)
    return min(max(s, 0.02), 0.6)


def split_scan(ct, ly):
    """Best single changepoint by standardised mean shift in log space.
    Returns (k, med_pre, med_post) or None. Means (not SSE) are used so a
    step is not absorbed as a slow ramp by a free-slope fit."""
    n = len(ct)
    p1 = [0.0] * (n + 1)
    for i in range(n):
        p1[i + 1] = p1[i] + ly[i]
    best = None
    for k in range(6, n - 6):
        if ct[k - 1] - ct[0] < 10.0:
            continue
        if n - k < 7 or ct[-1] - ct[k] < 14.0:
            continue
        npre = k
        npost = n - k
        diff = (p1[n] - p1[k]) / npost - p1[k] / npre
        score = diff * math.sqrt(npre * npost / n)
        if best is None or score > best[0]:
            best = (score, k, diff)
    if best is None or best[2] <= 0:
        return None
    k = best[1]
    return k, median(ly[:k]), median(ly[k:])


def pct(a, q):
    b = sorted(a)
    if not b:
        return 0.0
    x = q * (len(b) - 1)
    lo = int(x)
    hi = min(lo + 1, len(b) - 1)
    return b[lo] * (1.0 - (x - lo)) + b[hi] * (x - lo)


def slope_onset(ct, ly, k):
    """Onset of a gradual rise: earliest index where the next four
    readings are above baseline, the next eight sit clearly above the
    previous ten (a real departure, not a cyclic high phase), and the
    level 8-22 days out stays clearly elevated."""
    n = len(ct)
    m0 = pct(ly[:k], 0.40)
    for i in range(6, n - 4):
        if ct[i] - ct[0] < 10.0:
            continue
        if median(ly[i + 1:i + 5]) - m0 <= 0.03:
            continue
        pre = median(ly[max(0, i - 10):i])
        if median(ly[i + 1:i + 9]) - pre <= 0.08:
            continue
        end_vals = [ly[m] for m in range(i, n) if 8.0 <= ct[m] - ct[i] <= 22.0]
        if len(end_vals) < 3:
            continue
        if median(end_vals) > m0 + 0.22:
            return 0.5 * (ct[i] + ct[i + 1])
    return None


def find_onset(ct, ly, k, sig):
    """Walk back from the clearly-elevated region to the last reading at
    baseline level; onset is the midpoint to the next reading. This beats
    slow cyclic wander: the pre-onset series keeps revisiting baseline,
    while after onset it never does. Returns (onset, index of the last
    baseline reading, baseline) so callers can tell whether the walk-back
    found a genuine baseline return or landed mid-rise."""
    n = len(ct)
    m0 = pct(ly[:k], 0.40)
    late_vals = [ly[j] for j in range(n)
                 if ct[j] >= ct[-1] - 0.25 * (ct[-1] - ct[0])]
    if len(late_vals) < 3:
        late_vals = ly[-7:]
    late = median(late_vals)
    peak = pct(ly[k:], 0.90) if n - k >= 5 else late
    elev = max(late, peak) - m0
    if elev <= 0.05:
        return None, None, m0
    cross = m0 + 0.7 * elev
    # baseline upper edge from the clean early prefix (the pre-split
    # segment may already contain rise readings, inflating it)
    q90 = pct(ly[:max(8, n // 10)], 0.90)
    bar = m0 + max(0.12, 1.2 * (q90 - m0))
    for s in range(6, n - 4):
        if ct[s] - ct[0] < 10.0:
            continue
        if median(ly[s:s + 5]) <= cross:
            continue
        if median(ly[s:s + 10]) <= m0 + 0.65 * elev:
            continue
        lo = 0
        while lo < s and ct[lo] < ct[s] - 30.0:
            lo += 1
        j = None
        for m in range(s - 1, lo - 1, -1):
            if ly[m] <= bar:
                j = m
                break
        if j is None:
            return 0.5 * (ct[s - 1] + ct[s]), s - 1, m0
        return 0.5 * (ct[j] + ct[j + 1]), j, m0
    return None, None, m0


def classify_change(ct, ly, k, med_pre, med_post, sig):
    span = ct[-1] - ct[k]
    n = len(ct)

    def win(t0, t1, fallback):
        idx = [j for j in range(k, n) if t0 <= ct[j] <= t1]
        if len(idx) < 3:
            idx = fallback
        return idx

    mid = win(ct[k] + 0.15 * span, ct[k] + 0.45 * span, list(range(k, min(n, k + 7))))
    late = win(ct[-1] - 0.25 * span, ct[-1], list(range(max(k, n - 7), n)))
    elev_e = median([ly[j] for j in mid]) - med_pre
    elev_l = median([ly[j] for j in late]) - med_pre
    # slope over last 60% of post segment
    sidx = [j for j in range(k, n) if ct[j] >= ct[k] + 0.4 * span]
    slope_tot = 0.0
    if len(sidx) >= 4:
        xs = [ct[j] for j in sidx]
        ys = [ly[j] for j in sidx]
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        den = sum((x - mx) ** 2 for x in xs)
        if den > 0:
            slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
            slope_tot = slope * (ct[-1] - xs[0])
    if elev_e > 0.20 and elev_l < max(0.15, 0.5 * elev_e):
        return "spike_recovery"
    # spike whose recovery level stays above baseline: a burst of readings
    # well above the late level, lasting several days (a brief overshoot
    # on a step does not last that long)
    late_med = median([ly[j] for j in late])
    hi = [j for j in range(k, n)
          if ct[j] <= ct[k] + 0.5 * span and ly[j] > late_med + 0.26]
    if (len(hi) >= 4 and ct[hi[-1]] - ct[hi[0]] >= 3.0
            and median([ly[j] for j in hi]) - late_med > 0.35
            and median([ly[j] for j in hi]) - med_pre > 0.40):
        return "spike_recovery"
    if elev_l - elev_e > 0.22 or (slope_tot > 0.30 and elev_l > 0.30):
        return "sustained_rise"
    return "step_stable"


def spike_detect(ct, ly, sig):
    """Elevation then recovery, when the median split misses it."""
    n = len(ct)
    base = median(ly[:max(6, n // 4)])
    thr = base + max(0.30, 3.0 * sig)
    i = 0
    while i < n:
        if ly[i] > thr and i >= 6 and ct[i - 1] - ct[0] >= 10.0:
            j = i
            while j < n and ly[j] > thr:
                j += 1
            if (j - i >= 4 and ct[j - 1] - ct[i] >= 1.0) or \
                    (j - i >= 3 and ct[j - 1] - ct[i] >= 2.5):
                rec = [ly[m] for m in range(j, n)
                       if abs(ly[m] - base) < 0.25]
                if len(rec) >= 3 and n - i >= 7 and ct[-1] - ct[i] >= 14.0:
                    return 0.5 * (ct[i - 1] + ct[i]) if i > 0 else ct[i]
            i = j
        else:
            i += 1
    return None


def tail_check(ct, ly, sig, t_last_active):
    """Rule C: clear departure only at the very end, 2-5 elevated readings."""
    n = len(ct)
    if n < 8:
        return False
    base = median(ly[:max(6, int(0.6 * n))])
    thr = base + max(0.20, 3.0 * sig)
    # find earliest index in the last 40% starting a run that stays elevated
    start = int(0.6 * n)
    for i in range(start, n - 1):
        if ly[i] <= thr:
            continue
        tail = ly[i:]
        elev = [v for v in tail if v > thr]
        if len(elev) < 2:
            continue
        if tail[-1] <= thr:
            continue
        # recovery after the elevation -> restart transient, not C
        if sum(1 for v in tail if v < base + 0.10) >= 2:
            continue
        # return to an earlier high regime -> not C
        early = median(ly[:10])
        local = median(ly[max(0, i - 10):i])
        if abs(median(elev) - early) < 0.25 and early - local > 0.25:
            continue
        n_tail = len(elev)
        tail_time = t_last_active - 0.5 * (ct[i - 1] + ct[i])
        if 2 <= n_tail <= 5 and tail_time < 7.0:
            return True
        if n_tail == 6 or 7.0 <= tail_time < 14.0:
            return True
        return False
    return False


def solve(ts, vs):
    cut = floor_split(ts, vs)
    act_t = [t for t, v in zip(ts, vs) if cut is None or v > cut]
    act_v = [v for v in vs if cut is None or v > cut]
    if len(act_t) < 15:
        return "insufficient_data", None
    if act_t[-1] - act_t[0] < 14.0:
        return "insufficient_data", None
    ct, cv = deglitch(act_t, act_v)
    if len(ct) < 15:
        return "insufficient_data", None
    ly = [math.log(v) for v in cv]
    sig = noise_sigma(ly)
    res = split_scan(ct, ly)
    if res is not None:
        k, med_pre, med_post = res
        diff = med_post - med_pre
        npre = k
        npost = len(ct) - k
        if diff > max(0.15, 5.0 * sig * math.sqrt(1.0 / npre + 1.0 / npost)):
            label = classify_change(ct, ly, k, med_pre, med_post, sig)
            onset, walk_j, m0 = find_onset(ct, ly, k, sig)
            if label == "sustained_rise":
                # Walk-back is exact when it finds a genuine baseline
                # return; on gradual rises it lands mid-rise instead
                # (the readings around its last "baseline" point already
                # sit well above the baseline), and then the slope
                # onset is better.
                alt = slope_onset(ct, ly, k)
                walk_med = None
                if walk_j is not None:
                    walk_med = median(ly[max(0, walk_j - 2):walk_j + 1])
                # compare against the baseline median (not the 40th
                # percentile used for the walk-back bars, which sits
                # below the baseline centre when a cycle phase is low)
                base_med = median(ly[:k])
                if alt is not None and onset is not None \
                        and abs(alt - onset) > 4.0 and walk_med is not None \
                        and walk_med - base_med > 0.03:
                    onset = alt
                elif onset is None:
                    onset = alt
            if onset is None:
                onset = 0.5 * (ct[k - 1] + ct[k]) if 0 < k < len(ct) else ct[k]
            onset = min(max(onset, ts[0]), ts[-1])
            return label, onset
    sp = spike_detect(ct, ly, sig)
    if sp is not None:
        return "spike_recovery", min(max(sp, ts[0]), ts[-1])
    if tail_check(ct, ly, sig, act_t[-1]):
        return "insufficient_data", None
    return "no_change", None


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outp, exist_ok=True)
    for name in sorted(os.listdir(inp)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        try:
            with open(os.path.join(inp, name), "r", encoding="utf-8") as f:
                data = json.loads(f.read().strip())
            label, onset = solve(data["timestamps"], data["values"])
        except Exception:
            label, onset = "no_change", None
        with open(os.path.join(outp, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
