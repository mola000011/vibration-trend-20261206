"""Vibration trend classification and onset estimation (stdlib only).

Reads one JSON line per case: {"timestamps": [...days...], "values": [...]}.
Writes {"label": ..., "onset_time": ...} per case. Deterministic.
Method: log10 space; floor/active split by largest log-gap; isolated-glitch
removal; Rules A/B/C for insufficient_data; robust two-level changepoint
search (prefix sums, O(n)); shape tests split rise/step/spike; per-label
onset estimators (two-level midpoint for steps, flat+line breakpoint for
rises, sustained threshold crossing for spikes).
"""
import json
import math
import os


def med(a):
    b = sorted(a)
    n = len(b)
    return b[n // 2] if n % 2 else 0.5 * (b[n // 2 - 1] + b[n // 2])


def medfilt(y, w=3):
    n = len(y)
    out = []
    for i in range(n):
        lo = i - w if i - w > 0 else 0
        hi = i + w + 1 if i + w + 1 < n else n
        out.append(med(y[lo:hi]))
    return out


def floor_split(y, t=None):
    """Return indices of active readings (floor readings excluded).

    The largest log-gap plus a cluster-median difference > 0.40 dex marks
    a candidate split, but a gap alone cannot tell a floor from a step:
    the split is only taken when the time structure says floor. Floor
    readings sit in inactive blocks interleaved with active readings, or
    form a clean early block whose active tail is too short (Rule B) or
    whose level difference is very large. A clean temporal split with a
    long active tail and a moderate level difference is a step: keep it.
    A split isolating <4 readings on either side is a glitch, not a floor.
    """
    n = len(y)
    if n < 4:
        return list(range(n))
    s = sorted(y)
    g = 0.0
    gi = -1
    for i in range(n - 1):
        d = s[i + 1] - s[i]
        if d > g:
            g = d
            gi = i
    if g < 0.10 or gi < 0:
        return list(range(n))
    lo = s[:gi + 1]
    hi = s[gi + 1:]
    if len(lo) < 4 or len(hi) < 4:
        return list(range(n))
    if med(hi) - med(lo) <= 0.40:
        return list(range(n))
    thr = s[gi]
    if t is not None:
        lo_t = sorted(t[i] for i in range(n) if y[i] <= thr)
        hi_t = sorted(t[i] for i in range(n) if y[i] > thr)
        d = med(hi) - med(lo)
        # interleaved: a lower reading sandwiched between upper readings
        # in time (floor blocks sit between active readings)
        import bisect
        n_sand = 0
        for x in lo_t:
            i = bisect.bisect_left(hi_t, x)
            if 0 < i < len(hi_t):
                n_sand += 1
        interleaved = n_sand > 0.2 * len(lo_t)
        if not interleaved:
            # clean temporal split: a gradual rise keeps climbing through
            # the upper cluster (wide spread), a floor/step plateaus
            hi_sorted = sorted(hi)
            spread = (hi_sorted[int(0.9 * (len(hi_sorted) - 1))]
                      - hi_sorted[int(0.1 * (len(hi_sorted) - 1))])
            if spread > 0.25:
                return list(range(n))  # a gradual rise, not a floor
            # the lower level brackets the upper block in time (lower
            # readings both before and after it): the lower level is the
            # baseline around a bump, not a floor
            if lo_t[-1] > hi_t[-1] and lo_t[0] < hi_t[0]:
                return list(range(n))
            # floor at the end: the lower cluster sits entirely after
            # the upper cluster -> split; otherwise a clean split with
            # a long active tail and a moderate gap is a step, not a floor
            if lo_t[0] <= hi_t[-1]:
                upper_span = hi_t[-1] - hi_t[0]
                if len(hi_t) >= 7 and upper_span >= 14.0 and d <= 0.70:
                    return list(range(n))  # a step, not a floor
    act = [i for i in range(n) if y[i] > thr]
    # A bimodal lower part means the first split was at a step, not the
    # floor: re-split the removed part and keep only its lowest cluster
    # out. The lower sub-cluster must hold >=5 readings so a lone glitch
    # cannot trigger the re-split.
    low = [y[i] for i in range(n) if y[i] <= thr]
    if len(low) >= 10:
        ls = sorted(low)
        g2 = 0.0
        gj = -1
        for i in range(len(ls) - 1):
            d = ls[i + 1] - ls[i]
            if d > g2:
                g2 = d
                gj = i
        if g2 >= 0.25 and gj >= 0 and gj + 1 >= 5 and len(ls) - gj - 1 >= 5:
            if med(ls[gj + 1:]) - med(ls[:gj + 1]) > 0.45:
                thr2 = ls[gj]
                act = [i for i in range(n) if y[i] > thr2]
    return act


def flag_glitches(t, y):
    """Isolated single readings far from agreeing neighbours."""
    n = len(y)
    keep = [True] * n
    for i in range(n):
        nb = []
        for j in (i - 2, i - 1, i + 1, i + 2):
            if 0 <= j < n and j != i:
                nb.append(y[j])
        if len(nb) >= 2 and max(nb) - min(nb) < 0.15:
            if abs(y[i] - med(nb)) > 0.25:
                keep[i] = False
    return keep


def noise_sigma(y):
    d = [abs(y[i + 1] - y[i]) for i in range(len(y) - 1)]
    if not d:
        return 0.05
    return max(0.01, 1.4826 * med(d) / 1.4142)


def best_two_level(z, t):
    """Best single changepoint by L2 on z (prefix sums). Returns (k, gain)
    with pre>=6 readings spanning>=10d, post>=7 spanning>=14d, else None."""
    n = len(z)
    p = [0.0] * (n + 1)
    q = [0.0] * (n + 1)
    for i, v in enumerate(z):
        p[i + 1] = p[i] + v
        q[i + 1] = q[i] + v * v
    null = q[n] - p[n] * p[n] / n
    best = None
    best_gain = 0.0
    for k in range(6, n - 6):
        if t[k - 1] - t[0] < 10.0 or t[n - 1] - t[k] < 14.0:
            continue
        n2 = n - k
        if n2 < 7:
            continue
        c1 = q[k] - p[k] * p[k] / k
        s2 = p[n] - p[k]
        ss2 = q[n] - q[k]
        c2 = ss2 - s2 * s2 / n2
        gain = null - c1 - c2
        if gain > best_gain:
            best_gain = gain
            best = k
    return best, best_gain


def lsq_slope(t, y):
    n = len(t)
    mt = sum(t) / n
    my = sum(y) / n
    num = sum((t[i] - mt) * (y[i] - my) for i in range(n))
    den = sum((t[i] - mt) ** 2 for i in range(n))
    return num / den if den > 0 else 0.0


def breakpoint_tau(t, y, lo_k, hi_k):
    """Best flat-then-line breakpoint: y=a before tau, y=a+b*(t-tau) after,
    continuous at tau. Prefix sums give O(1) per candidate. Returns the
    split index whose time is the breakpoint, or None."""
    n = len(t)
    pt = [0.0] * (n + 1)
    py = [0.0] * (n + 1)
    ptt = [0.0] * (n + 1)
    pty = [0.0] * (n + 1)
    pyy = [0.0] * (n + 1)
    for i in range(n):
        pt[i + 1] = pt[i] + t[i]
        py[i + 1] = py[i] + y[i]
        ptt[i + 1] = ptt[i] + t[i] * t[i]
        pty[i + 1] = pty[i] + t[i] * y[i]
        pyy[i + 1] = pyy[i] + y[i] * y[i]
    tot_yy = pyy[n]
    best = None
    best_sse = None
    for k in range(lo_k, hi_k + 1):
        tau = t[k]
        n2 = n - k
        if n2 < 2:
            continue
        s1 = py[k]
        sy = py[n] - py[k]
        st = pt[n] - pt[k]
        stt = ptt[n] - ptt[k]
        sty = pty[n] - pty[k]
        su = st - n2 * tau
        suu = stt - 2.0 * tau * st + n2 * tau * tau
        suy = sty - tau * sy
        # solve (n*a + su*b = s1+sy), (su*a + suu*b = suy)
        det = n * suu - su * su
        if det <= 1e-12:
            continue
        a = ((s1 + sy) * suu - su * suy) / det
        b = (n * suy - su * (s1 + sy)) / det
        if b <= 0:
            continue
        sse = tot_yy - a * (s1 + sy) - b * suy
        if best_sse is None or sse < best_sse:
            best_sse = sse
            best = k
    return best


def rise_onset(t, y):
    """Onset of a sustained rise. Flat+line breakpoint first; then look for
    a second breakpoint on the post segment: a near-flat pause followed by
    a much steeper rise means the true onset is the second breakpoint (the
    pause is a slow wander, not the trend). Returns a time or None."""
    n = len(t)
    lo = 6
    while lo < n - 7 and t[lo - 1] - t[0] < 10.0:
        lo += 1
    hi = n - 7
    while hi > lo and t[-1] - t[hi] < 14.0:
        hi -= 1
    if hi < lo:
        return None
    bk = breakpoint_tau(t, y, lo, hi)
    if bk is None:
        return None
    t1 = t[bk]
    k1 = bk
    if n - k1 < 20:
        return t1
    pt = t[k1:]
    py = y[k1:]
    lo2 = 6
    while lo2 < len(pt) - 7 and pt[lo2 - 1] - pt[0] < 10.0:
        lo2 += 1
    hi2 = len(pt) - 7
    while hi2 > lo2 and pt[-1] - pt[hi2] < 14.0:
        hi2 -= 1
    if hi2 < lo2:
        return t1
    bk2 = breakpoint_tau(pt, py, lo2, hi2)
    if bk2 is None:
        return t1
    if pt[bk2] - pt[0] < 5.0:
        return t1
    if len(pt) - bk2 < 7 or pt[-1] - pt[bk2] < 20.0:
        return t1
    s1 = lsq_slope(pt[:bk2], py[:bk2]) if bk2 > 3 else 0.0
    s2 = lsq_slope(pt[bk2:], py[bk2:]) if len(pt) - bk2 > 3 else 0.0
    if s1 < 0.003 and s2 > max(0.008, 3.0 * s1):
        return pt[bk2]
    return t1


def rule_c(t, y, sig):
    """Tail-only departure (2-5 elevated readings, <7d to end) -> True."""
    n = len(t)
    if n < 7:
        return False
    # the noise scale must come from the pre-tail portion: the tail
    # jump itself inflates the first-difference sigma and would hide it
    sig_local = noise_sigma(y[:-5]) if n > 10 else sig
    base = med(y[:-5])
    need = max(0.12, 3.0 * sig_local)
    for k in (5, 4, 3, 2):
        tail = y[n - k:]
        # the tail as a whole must be elevated (median), with no
        # reading near baseline; requiring every reading above the full
        # bar is brittle when the noise scale is large
        if med(tail) > base + need and min(tail) > base + 0.5 * need:
            # the tail must JUMP from the level just before it: a
            # gradual ramp's top is elevated vs the overall median too,
            # but it is not a tail-only departure
            pre = y[max(0, n - k - 5):n - k]
            if pre and med(tail) - med(pre) < need:
                continue
            # a steep rising trend into the tail is a ramp, not a jump
            # (a genuine tail departure sits on a flat baseline)
            pre10 = y[max(0, n - k - 10):n - k]
            pre10_t = t[max(0, n - k - 10):n - k]
            if len(pre10) >= 4 and lsq_slope(pre10_t, pre10) > 0.015:
                continue
            mid = 0.5 * (t[n - k - 1] + t[n - k])
            if t[-1] - mid >= 7.0:
                return False
            if tail[-1] < tail[0] - 0.15:
                return False  # decaying restart transient
            tm = med(tail)
            # a return to an earlier high regime is not a departure
            for w in range(0, n - k - 4):
                if abs(med(y[w:w + 5]) - tm) < 0.10:
                    return False
            return True
    return False


def detect_spike(tc, yc, sig):
    """Find a genuine multi-reading, multi-day elevation that recovers.
    Independent of the two-level changepoint (a brief spike leaves the
    segment medians untouched). Returns an onset time or None. Rejects:
    a bump that is just the crest of the slow wander (peak must clear
    3x the smoothed wander scale), a bump right after a long inactive
    gap (a restart transient), and a bump with no visible recovery."""
    n = len(tc)
    if n < 12:
        return None
    z = medfilt(yc, 1)
    base = med(yc)
    dev = max(s - base for s in z)
    if dev < max(0.15, 3.0 * sig):
        return None
    level = base + 0.5 * dev
    pk = max(range(n), key=lambda i: z[i])
    a = pk
    while a > 0 and z[a - 1] > level:
        a -= 1
    b = pk
    while b < n - 1 and z[b + 1] > level:
        b += 1
    # the peak must stand clear of the baseline's own upper envelope:
    # a wander crest does not (it IS the envelope), a spike does
    rest = [z[i] for i in range(n) if i < a or i > b]
    if rest:
        rs = sorted(rest)
        p90 = rs[int(0.9 * (len(rs) - 1))]
        if z[pk] - p90 < 0.08:
            return None
    if b - a + 1 < 3 or tc[b] - tc[a] < 2.0:
        return None
    pre = [i for i in range(n) if tc[i] < tc[a]]
    if len(pre) < 6 or tc[pre[-1]] - tc[pre[0]] < 10.0:
        return None
    gaps = [tc[i + 1] - tc[i] for i in range(n - 1)]
    mgap = med(gaps) if gaps else 0.0
    if a > 0 and tc[a] - tc[a - 1] > max(7.0, 3.0 * mgap):
        return None  # right after a long inactive gap: restart transient
    post = [i for i in range(n) if tc[i] > tc[b]]
    if len(post) < 3:
        return None
    rec = [yc[i] for i in post if tc[b] + 5.0 <= tc[i] <= tc[b] + 25.0]
    if len(rec) < 3:
        rec = [yc[i] for i in post[-3:]]
    # walk back over the elevated leading edge to the last baseline
    # reading, then take the pre-bump level from the readings before it
    j = a
    while j > 0 and yc[j - 1] > base + 0.10:
        j -= 1
    pre_base = med(yc[max(0, j - 7):j]) if j > 0 else base
    # the bump must stand clearly above its LOCAL pre-bump level: a
    # wander crest on a plateau does not
    run_med = med([yc[i] for i in range(a, b + 1)])
    if run_med - pre_base < 0.15:
        return None
    # the recovery must return to the pre-bump level: a step overshoot
    # recovers to the new post-step level, far above the pre-bump level
    if abs(med(rec) - pre_base) > 0.15:
        return None  # never recovers to the pre-bump level
    return 0.5 * (tc[j - 1] + tc[j]) if j > 0 else tc[j]


def model_sse(t, y):
    """Best two-level SSE and best flat+line SSE on the raw series
    (prefix sums, O(n)). Returns ((k, sse), (k, sse, tau, slope)) with
    either entry None when no valid split exists."""
    n = len(t)
    p = [0.0] * (n + 1)
    q = [0.0] * (n + 1)
    for i, v in enumerate(y):
        p[i + 1] = p[i] + v
        q[i + 1] = q[i] + v * v
    best2 = None
    for k in range(6, n - 6):
        if t[k - 1] - t[0] < 10.0 or t[n - 1] - t[k] < 14.0:
            continue
        n2 = n - k
        if n2 < 7:
            continue
        c1 = q[k] - p[k] * p[k] / k
        s2 = p[n] - p[k]
        ss2 = q[n] - q[k]
        c2 = ss2 - s2 * s2 / n2
        sse = c1 + c2
        if best2 is None or sse < best2[1]:
            best2 = (k, sse)
    pt = [0.0] * (n + 1)
    py = [0.0] * (n + 1)
    ptt = [0.0] * (n + 1)
    pty = [0.0] * (n + 1)
    pyy = [0.0] * (n + 1)
    for i in range(n):
        pt[i + 1] = pt[i] + t[i]
        py[i + 1] = py[i] + y[i]
        ptt[i + 1] = ptt[i] + t[i] * t[i]
        pty[i + 1] = pty[i] + t[i] * y[i]
        pyy[i + 1] = pyy[i] + y[i] * y[i]
    tot_yy = pyy[n]
    bestf = None
    lo = 6
    while lo < n - 7 and t[lo - 1] - t[0] < 10.0:
        lo += 1
    hi = n - 7
    while hi > lo and t[-1] - t[hi] < 14.0:
        hi -= 1
    for k in range(lo, hi + 1):
        tau = t[k]
        n2 = n - k
        if n2 < 2:
            continue
        s1 = py[k]
        sy = py[n] - py[k]
        st = pt[n] - pt[k]
        stt = ptt[n] - ptt[k]
        sty = pty[n] - pty[k]
        su = st - n2 * tau
        suu = stt - 2.0 * tau * st + n2 * tau * tau
        suy = sty - tau * sy
        det = n * suu - su * su
        if det <= 1e-12:
            continue
        a = ((s1 + sy) * suu - su * suy) / det
        b = (n * suy - su * (s1 + sy)) / det
        if b <= 0:
            continue
        sse = tot_yy - a * (s1 + sy) - b * suy
        if bestf is None or sse < bestf[1]:
            bestf = (k, sse, tau, b)
    return best2, bestf


def classify(t, v):
    n = len(t)
    y = [math.log10(x) for x in v]
    act = floor_split(y, t)
    ta = [t[i] for i in act]
    ya = [y[i] for i in act]
    m = len(ta)
    if m < 15 or ta[-1] - ta[0] < 14.0:
        return {"label": "insufficient_data", "onset_time": None}
    keep = flag_glitches(ta, ya)
    tc = [ta[i] for i in range(m) if keep[i]]
    yc = [ya[i] for i in range(m) if keep[i]]
    if len(tc) < 15:
        tc, yc = ta, ya
    sig = noise_sigma(yc)
    if rule_c(tc, yc, sig):
        return {"label": "insufficient_data", "onset_time": None}
    sp = detect_spike(tc, yc, sig)
    if sp is not None:
        return {"label": "spike_recovery",
                "onset_time": min(max(sp, t[0]), t[-1])}
    z = medfilt(yc)
    k, _gain = best_two_level(z, tc)
    if k is None:
        return {"label": "no_change", "onset_time": None}
    npre = k
    npost = len(tc) - k
    mpre = med(yc[:k])
    mpost = med(yc[k:])
    shift = mpost - mpre
    se = sig * math.sqrt(1.0 / npre + 1.0 / npost)
    if shift < max(0.07, 5.0 * se):
        return {"label": "no_change", "onset_time": None}
    # rise vs step: compare a flat+line model against the two-level
    # model on the raw series. A gradual ramp is fit far better by a
    # line; a jump is fit far better by two levels. A slow drift is
    # also fit by a line, so a rise additionally needs a real total
    # climb, not just a better line fit.
    best2, bestf = model_sse(tc, yc)
    if best2 is not None and bestf is not None:
        ratio = bestf[1] / best2[1] if best2[1] > 0 else 1.0
        climb = bestf[3] * (tc[-1] - bestf[2])
        if ratio < 0.95 and climb > max(0.15, 4.0 * sig):
            onset = rise_onset(tc, yc)
            if onset is None:
                onset = tc[k]
            return {"label": "sustained_rise",
                    "onset_time": min(max(onset, t[0]), t[-1])}
    # step: midpoint between last pre-level and first SUSTAINED crossing
    # (a single wander crest crossing the midpoint must not trigger it)
    mid = 0.5 * (mpre + mpost)
    zs = medfilt(yc, 1)
    j = None
    for i in range(k, len(tc)):
        if zs[i] > mid and med(yc[i:i + 3]) > mid:
            j = i
            break
    if j is None:
        j = k
    onset = 0.5 * (tc[j - 1] + tc[j]) if j > 0 else tc[j]
    return {"label": "step_stable",
            "onset_time": min(max(onset, t[0]), t[-1])}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            data = json.loads(f.read())
        out = classify(data["timestamps"], data["values"])
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
