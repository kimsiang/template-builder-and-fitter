"""PulseFit injection study. The matching notebook cells are the documentation."""
from random import Random
from math import isfinite
import pulsefit as pf

# %% design
PERIOD = 1.25
GAPS = (3.0, 3.75, 4.0, 4.55, 4.9, 5.0, 5.1, 5.25, 5.5, 6.0, 7.5, 9.8, 12.5)
RATIOS = (0.02, 0.05, 0.10, 0.25, 0.50, 1.00)
NOISE = (1.65, 4.0, 8.0)
STRONG, BASE, FLOOR = 2450.0, 120.0, -1000
SEED, TOL = 742190, 0.5
source = pf.TemplateFitter()
selection = pf.FinderOptions(
    negative_polarity=True, peak_cutoff=-100, residual_cutoff=20,
    ratio_cutoff=0.025, dead_time=3, scale_cutoff=30, max_pulses=4,
)

def validate_grid():
    # The seed encodes each axis in thousandths. Avoid shared random streams.
    for values in (GAPS, RATIOS, NOISE):
        if (not values or not all(isfinite(v) and v > 0 for v in values) or
                len({round(v * 1000) for v in values}) != len(values)):
            raise ValueError("each axis needs positive, distinct settings at seed precision")
    if max(RATIOS) > 1 or not isfinite(PERIOD) or PERIOD <= 0:
        raise ValueError("check the sampling period and weak/strong ratios")
    if not isfinite(TOL) or TOL <= 0:
        raise ValueError("use a positive matching tolerance")


def design():
    validate_grid()
    for noise in NOISE:
        yield 0.0, 0.0, noise, 1000  # isolated controls
        for ratio in RATIOS:
            for gap in GAPS:
                n = 500 if ratio == 1 and noise == NOISE[0] else 200
                yield gap, ratio, noise, n

# %% simulate
def digitize(t, gap, ratio, noise, early, rng):
    a, b = (ratio, 1.0) if early else (1.0, ratio)
    shifts = (t, t + gap / PERIOD)
    sizes = (-STRONG * a, -STRONG * b)
    trace = []
    for i in range(128):
        v = BASE + sizes[0] * source.evaluate(i - shifts[0])
        if ratio:
            v += sizes[1] * source.evaluate(i - shifts[1])
        trace.append(round(v + rng.normalvariate(0, noise)))
    return [max(FLOOR, y) for y in trace], shifts, sizes, min(trace) < FLOOR

def clock_offset(model):
    offsets = []
    for i in range(64):
        t = 34 + (i + 0.5) / 64
        adc, *_ = digitize(t, 0, 0, 0, False, Random(i))
        fit = model.find(adc, sigma=1.65, options=selection)
        if not fit.converged or len(fit.times) != 1:
            raise ValueError(f"Clock calibration failed at phase index {i}")
        offsets.append(fit.times[0] - t)
    return sum(offsets) / len(offsets)

# %% trial
def injection(gap, ratio, noise, k):
    # Stable seeds make individual events replayable in any order.
    seed = (SEED, round(1000*gap), round(1000*ratio), round(1000*noise), k)
    rng = Random(str(seed))
    t = 34 + rng.random()
    early = bool(ratio and ratio < 1 and rng.random() < 0.5)
    return early, digitize(t, gap, ratio, noise, early, rng)


def trial(model, offset, gap, ratio, noise, k):
    early, (adc, shifts, sizes, clip) = injection(gap, ratio, noise, k)
    fit = model.find(adc, sigma=noise, options=selection)
    return score_trial(fit, offset, gap, ratio, noise, k, early, shifts, sizes, clip)


def score_trial(fit, offset, gap, ratio, noise, k, early, shifts, sizes, clip):
    hits = sorted(zip(fit.times, fit.scales))
    n = len(hits) if fit.converged else 0
    dt = ds = dg = None
    if ratio and n == 2:
        err = [hits[i][0] - offset - shifts[i] for i in (0, 1)]
        dt = max(map(abs, err))
        ds = max(abs(hits[i][1] / sizes[i] - 1) for i in (0, 1))
        dg = PERIOD * (err[1] - err[0])
    return dict(gap_ns=gap, ratio=ratio, noise_adc=noise, event=k,
                phase=shifts[0]-34, weak_first=int(early), clipped=int(clip),
                n_found=n, status=fit.status, max_time_err=dt,
                max_rel_scale_err=ds, gap_err_ns=dg)

# %% retry
def retry_single(model, adc, sigma, fit):
    """Apply the package retry with the same cuts used in the injection study."""
    return pf.retry_single(model, adc, fit, sigma=sigma,
                           options=selection, chi2_limit=5.0)

# %% holdout
CHECKS = (("single", 1000), ("5.25", 1000), ("5.50", 1000), ("uniform", 3000))

def check_injection(group, k):
    rng = Random(f"check-49217-{group}-{k}")
    ratio = float(group != "single")
    if group == "uniform":
        gap = 12.5 - 7.5*rng.random()
    else:
        gap = float(group) if ratio else 0.
    noise = 1.65
    adc, t, scales, clip = digitize(34+rng.random(), gap, ratio, noise, False, rng)
    return gap, noise, adc, t


def check_trial(model, offset, group, k):
    gap, noise, adc, t = check_injection(group, k)
    base = model.find(adc, sigma=noise, options=selection)
    alt = retry_single(model, adc, noise, base)

    return score_check(base, alt, offset, group, k, gap, t)


def score_check(base, alt, offset, group, k, gap, t):
    def passed(result):
        n = len(result.times)
        if group == "single":
            return int(result.converged and n > 1)  # false split
        return int(result.converged and n == 2 and all(
            abs(v-offset-u) <= TOL for v, u in zip(sorted(result.times), t)))

    return dict(group=group, event=k, gap_ns=gap, before=passed(base),
                after=passed(alt), changed=int(alt is not base))
