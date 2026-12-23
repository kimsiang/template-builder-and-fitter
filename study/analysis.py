"""Include failures in all denominators and reject inconsistent event records."""
from .experiment import TOL, design

# %% score
from collections import defaultdict
from math import isfinite, sqrt

def interval(k, n):
    """Pointwise, two-sided 95% binomial score interval."""
    if type(n) is not int or type(k) is not int or not 0 <= k <= n or n <= 0:
        raise ValueError("expected integer counts with 0 <= k <= n and n > 0")
    p, z = k/n, 1.959963984540054
    mid = (k + z*z/2) / (n + z*z)
    half = z * sqrt(n*p*(1-p) + z*z/4) / (n + z*z)
    return (0. if k == 0 else mid-half, 1. if k == n else mid+half)

def accepted(row, tol=TOL, scale_limit=None):
    if int(row["n_found"]) != 2 or row.get("status", "ok") != "ok":
        return False
    dt = float(row["max_time_err"])
    return (0 <= dt <= tol and (scale_limit is None or
            0 <= float(row["max_rel_scale_err"]) <= scale_limit))

# %% count
def integer(row, key):
    value = row[key]
    if isinstance(value, str):
        value = int(value)
    if type(value) is not int or value < 0:
        raise ValueError(f"invalid count in {key}")
    return value


def flag(row, key):
    value = integer(row, key)
    if value > 1:
        raise ValueError(f"{key} must be 0 or 1")
    return value


def check_ids(rows, n):
    if len(rows) != n or {integer(h, "event") for h in rows} != set(range(n)):
        raise ValueError("duplicate, invalid or missing event IDs")


def check_row(h, ratio):
    count = integer(h, "n_found")
    if not h["status"] or (h["status"] == "ok") != (count > 0):
        raise ValueError("inconsistent finder status and multiplicity")
    if not 0 <= float(h["phase"]) < 1:
        raise ValueError("phase outside the sample")
    if flag(h, "weak_first") and ratio in (0, 1):
        raise ValueError("unexpected weak-first flag")
    flag(h, "clipped")
    fields = ("max_time_err", "max_rel_scale_err", "gap_err_ns")
    if ratio and count == 2:
        if any(h[key] in (None, "") for key in fields):
            raise ValueError("missing two-hit errors")
        dt, ds, dg = [float(h[key]) for key in fields]
        if not all(map(isfinite, (dt, ds, dg))) or min(dt, ds) < 0:
            raise ValueError("invalid two-hit errors")
    elif any(h[key] not in (None, "") for key in fields):
        raise ValueError("unexpected errors outside a two-hit pair")
    return count


def bounds(k, n):
    lo, hi = interval(k, n)
    return dict(low95=lo, high95=hi, perfect_lower95=0.05**(1/n) if k == n else None)


def summarize(events, *, plan=None, tol=TOL):
    if not isfinite(tol) or tol <= 0:
        raise ValueError("use a finite positive matching tolerance")
    jobs = list(design() if plan is None else plan)
    cells = defaultdict(list)
    keys = ("gap_ns", "ratio", "noise_adc")
    for row in events:
        cells[tuple(float(row[key]) for key in keys)].append(row)
    if not jobs or len(jobs) != len(cells) or set(cells) != {tuple(j[:3]) for j in jobs}:
        raise ValueError("event grid does not match design")
    pairs, singles = {}, {}
    for gap, r, noise, n in jobs:
        group = cells[gap, r, noise]
        check_ids(group, n)
        counts = [check_row(h, r) for h in group]
        if not r:
            f = sum(i >= 2 for i in counts)
            singles[noise] = dict(noise_adc=noise, trials=n, failed=counts.count(0),
                                  split=f, rate=f/n, **bounds(f, n))
            continue
        good = [h for h in group if accepted(h, tol)]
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
            scale_ok=sum(accepted(h, tol, scale_limit=0.20) for h in group),
            weak_first=early, weak_first_ok=early_ok,
            gap_rms_ns=sqrt(sum(float(h["gap_err_ns"])**2 for h in good)/k)
                       if k else None)
    return pairs, singles

# %% validate
def validate_checks(rows, plan):
    out = {}
    rows, plan = list(rows), list(plan)
    for name, n in plan:
        if name in out or n < 1:
            raise ValueError("invalid validation group")
        subset = [h for h in rows if h["group"] == name]
        check_ids(subset, n)
        counts = [0, 0, 0]
        for h in subset:
            gap = float(h["gap_ns"])
            valid = (5 < gap <= 12.5 if name == "uniform"
                     else gap == (0. if name == "single" else float(name)))
            if not valid:
                raise ValueError("gap outside validation group")
            a, b, changed = (flag(h, f) for f in ("before", "after", "changed"))
            if (a and changed) or (not changed and a != b):
                raise ValueError("inconsistent paired retry record")
            for i, value in enumerate((a, b, changed)):
                counts[i] += value
        out[name] = counts
    if not plan or len(rows) != sum(n for name, n in plan):
        raise ValueError("unexpected validation trials")
    return out
