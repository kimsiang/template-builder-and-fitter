"""Count all eligible trials, including failed fits and saturated waveforms."""
from .experiment import TOL, GAPS, NOISE, RATIOS, design

# %% score
from math import sqrt
from collections import defaultdict

def interval(k, n):
    """Two-sided 95% binomial score interval."""
    p, z = k / n, 1.959963984540054
    mid = (k + z*z / 2) / (n + z*z)
    half = z * sqrt(n*p*(1-p) + z*z/4) / (n + z*z)
    return max(0., mid-half), min(1., mid+half)

def accepted(row, tol=TOL, scale_limit=None):
    return (int(row["n_found"]) == 2 and
            float(row["max_time_err"]) <= tol and
            (scale_limit is None or float(row["max_rel_scale_err"]) <= scale_limit))

def summarize(events):
    cells = defaultdict(list)
    keys = ("gap_ns", "ratio", "noise_adc")
    for row in events:
        cells[tuple(float(row[key]) for key in keys)].append(row)
    if set(cells) != {job[:3] for job in design()}:
        raise ValueError("Event grid does not match design")
    pairs, singles = {}, {}
    for gap, r, noise, n in design():
        group = cells[gap, r, noise]
        if len(group) != n or {int(h["event"]) for h in group} != set(range(n)):
            raise ValueError("Duplicate or missing event IDs")
        counts = [int(h["n_found"]) for h in group]
        if not r:
            f = sum(i >= 2 for i in counts)
            singles[noise] = dict(noise_adc=noise, trials=n, failed=counts.count(0),
                                  split=f, rate=f/n, **bounds(f, n))
            continue
        good = [h for h in group if accepted(h)]
        k = len(good)
        early = sum(int(h["weak_first"]) for h in group)
        early_ok = sum(int(h["weak_first"]) for h in good)
        pairs[gap, r, noise] = dict(
            gap_ns=gap, ratio=r, noise_adc=noise, trials=n, separated=k,
            efficiency=k/n, **bounds(k, n), no_fit=counts.count(0),
            one=counts.count(1), wrong_time=counts.count(2)-k,
            extra=sum(i > 2 for i in counts),
            clipped=sum(int(h["clipped"]) for h in group),
            tight=sum(accepted(h, tol=0.25) for h in group),
            scale_ok=sum(accepted(h, scale_limit=0.20) for h in group),
            weak_first=early, weak_first_ok=early_ok,
            gap_rms_ns=sqrt(sum(float(h["gap_err_ns"])**2 for h in good)/k)
                       if k else None)
    return pairs, singles

def bounds(k, n):
    lo, hi = interval(k, n)
    return dict(low95=lo, high95=hi, perfect_lower95=0.05**(1/n) if k == n else None)

# %% validate
def validate_checks(rows, plan):
    out = {}
    for name, n in plan:
        subset = [h for h in rows if h["group"] == name]
        if len(subset) != n or {int(h["event"]) for h in subset} != set(range(n)):
            raise ValueError("Check the independent validation sample")
        out[name] = [sum(int(h[field]) for h in subset)
                     for field in ("before", "after", "changed")]
    if len(rows) != sum(n for name, n in plan):
        raise ValueError("Unexpected validation trials")
    return out
