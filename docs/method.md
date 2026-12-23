# How PulseFit builds a template and finds pulses

Read the [executed notebook](../PulseFit-Tutorial.ipynb) for the complete example, or continue to the [C++ walkthrough](cpp/README.md) or [Python quick start](../pulsefit/README.md).

## From a SiPM waveform to a pulse measurement

A **pulse island** is a short stretch of digitized samples that may contain one hit or several overlapping hits. A **template** is the empirical shape of one isolated pulse. It captures the response of the photosensor and its readout, including any tail after the main peak.

### Choose a calibration for each channel and source

A silicon photomultiplier (SiPM) can respond differently to a beam shower and a laser flash. Build separate templates for each channel and signal type. Keep the sample period, gain settings and run range with each calibration.

| Example calibration key | Training sample | Apply it to |
|---|---|---|
| `channel00_beam` | Isolated beam hits on channel 00 | Beam islands from channel 00 |
| `channel00_laser` | Isolated laser flashes on channel 00 | Laser islands from channel 00 |
| `channel01_laser` | Laser flashes on a different SiPM | That SiPM’s laser data |

These keys illustrate a storage convention. The tutorial generates one synthetic calibration called `channel00_laser.csv`. A production analysis can index the CSV files and their build summaries in a calibration database. The standalone fitter requires only the selected template.

### How many hits are in the island?

1. **Start with one pulse.** The automatic finder uses the waveform extremum to propose a time. It fits one time, one scale and a constant pedestal.
2. **Look for a second signal.** The finder searches the residual in the pulse direction. It adds a candidate and refits all pulses together if the residual passes the search cuts.
3. **Keep the accepted model.** Each extra pulse adds two parameters. For $K$ pulses there are $2K+1$ fitted parameters. Close pulses can become hard to distinguish because their shifted shapes look alike.

When the number of hits is known independently, supply one initial time per hit. This bypasses the search. A successful two-seed fit alone cannot measure two-pulse finding efficiency.

### When does one shape work?

Reusing a shape limits the number of free parameters and lets many samples constrain the time and integral. This works when the pulse shape is stable over the relevant energy range. Check isolated pulses in independent amplitude bins. Align and area-normalize them, then compare their leading edges, tails and mean residuals. A systematic trend can signal saturation or a changing response. Check the calibration before interpreting the excess as another hit.

## What does a fit measure?

A single pulse follows $f(t)=s\,T(t-t_0)+P$. For $N$ ADC values $y_i$ at sample coordinates $x_i$, fit $K$ pulses with one shared pedestal $P$. Each pulse has a time $t_j$ and a scale $s_j$.

$$
m_i=P+\sum_{j=1}^{K}s_j\,T(x_i-t_j)
$$

$$
\chi^2=\sum_{i=1}^{N}\left(\frac{y_i-m_i}{\sigma_i}\right)^2,\qquad \nu=N-2K-1.
$$

Each $\sigma_i$ is the noise standard deviation of sample $i$. For fixed times, weighted least squares gives all scales and the pedestal. The fitter uses template derivatives to update the times and checks local curvature. Defaults are 200 updates and a tolerance of 0.0001 sample. Two starting points can lead to different solutions.

### Reading a fit result

| Attribute | Physical interpretation |
|---|---|
| `converged`, `status` | Check these first. A converged fit can still miss a pulse. |
| `times` | Shifts of the template origin in sample periods. Multiply by the sampling period for ns. |
| `scales` | Signed integrals in ADC counts × samples for a unit-area template. Negative signals give negative scales. |
| `pedestal` | The common baseline in ADC counts. Add it once to the total signal. |
| `model`, `residuals` | Predicted ADC samples and pulls $(y_i-m_i)/\sigma_i$. |
| `chi2` | **Reduced** $\chi^2/\nu$ using the supplied per-sample uncertainties. |
| `covariance` | Local covariance of the times, then the scales, then the pedestal. |

### Timing and energy conventions

The builder places the positive peak of the learned template at zero. An imported shape can use another origin. A constant offset cancels in the difference between two fitted times on one channel. Calibrate offsets before comparing channels.

The template has unit area in **sample** coordinates. A scale magnitude is an integral proxy. Multiply by the sample period for ADC counts × ns. Conversion to MeV requires a channel calibration and any relevant gain corrections. A peak value in ADC counts differs from an integrated scale.

Fit uncertainties assume independent, known sample noise, a fixed template and a chosen number of pulses. They exclude the uncertainty of template construction and of deciding how many pulses are present.

## Build a channel template

For each candidate, find the extremum at sample $k$. The 16 samples immediately before $[k-12,k+68]$ estimate the pedestal and noise. Reject unusable traces, subtract the pedestal and orient the main excursion upward. Dividing by the finite-window sum gives pulses of different sizes equal weight.

Let $d_L$ and $d_R$ be the drops from the peak to its immediate neighbors. The alignment statistic is

$$
q=\frac{2}{\pi}\operatorname{atan2}(d_L,d_R),\qquad \phi=\widehat F(q)-\tfrac{1}{2}.
$$

For uniform arrivals, the empirical cumulative distribution $\widehat F$ maps the statistic to sub-sample phase. Ties use mid-ranks. Within each phase bin the builder trims 10% from each tail at every lag, averages the remaining values, fits a natural cubic spline, centers its peak and normalizes the area.

## How ten phases fill one clock tick

**Phase** describes where a pulse peak falls relative to the digitizer clock. The ADC samples one point per tick. Pulses arriving at different fractions of a tick sample different parts of the same underlying shape.

1. Subtract the pedestal, correct the polarity and divide each isolated pulse by its area. This prevents the largest pulses from dominating the average.
2. Sort by estimated phase. In this example, 400 pulses fill ten bins of 40. At each lag the builder trims four values from each end and averages the remaining 32.
3. If a bin has mean phase $\bar\phi$, place its mean at lag $\ell-\bar\phi$. Interleave all bins and fit a natural cubic spline through the resulting points. Shift the peak to zero and normalize the final area.

![Ten phase groups trace the interpolated pulse. The enlarged rising edge contains ten points from a single sample interval.](figures/phase-interleaving.png)

**Read the rising edge.** The shaded interval spans one clock tick. Each symbol in the enlarged view comes from a different phase bin at lag −2. For a peak 0.35 sample after the clock tick, the point lies at −2.35 before recentering. Subtracting the measured peak offset of −0.11 places it at **−2.24 samples**.

The ten points sample the average shape more finely than one trace can. The saved grid has a spacing of 0.01 sample. Neither that spacing nor the number of phase bins establishes the timing resolution of a single event.

### Inspect the points yourself

`built.phase_profiles` holds each occupied bin’s mean phase, count and trimmed values. For the plotted heights divide those values by `built.normalization`. These diagnostics live in the build result. The reusable CSV stores the final shape and its summary.

## Why only the times need a nonlinear search

For the two-pulse island, the fit has five parameters. Hold the two arrival times fixed and only three unknowns remain. Both scales and the pedestal enter linearly.

$$
A_i=\frac{1}{\sigma_i}\left[T(x_i-t_1),\;T(x_i-t_2),\;1\right],\qquad b_i=\frac{y_i}{\sigma_i}.
$$

Each row represents one ADC sample. Dividing both sides by its noise standard deviation gives the required inverse-variance weight in $\chi^2$. The last column represents a single shared pedestal.

$$
\hat{\beta}=\underset{\beta}{\arg\min}\,\lVert b-A\beta\rVert^2,\qquad \beta=(s_1,s_2,P)^\mathsf{T}.
$$

The fitter alternates a linear solve with an update of the times. The following independent NumPy calculation repeats the linear solve at two sets of times. The first pair of times is illustrative. The second comes from the automatic fit in Section 5.

The following cell uses `pair`, `fitter` and `two` from the [notebook](../PulseFit-Tutorial.ipynb).

```python
import numpy as np

def fixed_times(times):
    pulses = [[fitter.evaluate(t - t0) for t in pair.time] for t0 in times]
    sigma = np.asarray(pair.sigma)
    A = np.column_stack([*pulses, np.ones(len(sigma))]) / sigma[:, None]
    y = np.asarray(pair.value) / sigma
    beta, _, rank, _ = np.linalg.lstsq(A, y, rcond=None)
    assert rank == len(times) + 1
    return beta, np.sum((y - A @ beta)**2)

_, trial_chi2 = fixed_times((34, 40))
beta, fit_chi2 = fixed_times(two.times)
ndof = len(pair.value) - (2 * len(two.times) + 1)
np.testing.assert_allclose(beta, [*two.scales, two.pedestal], rtol=1e-10)
assert two.ndof == ndof and fit_chi2 < trial_chi2
np.testing.assert_allclose(fit_chi2 / ndof, two.chi2, rtol=1e-10)
print(f"χ² at (34, 40) = {trial_chi2:.2f}, at fitted times = {fit_chi2:.2f}")
print(f"χ²/ndof = {fit_chi2:.2f}/{ndof} = {fit_chi2/ndof:.4f}")
```

```text
χ² at (34, 40) = 23245.93, at fitted times = 156.59
χ²/ndof = 156.59/123 = 1.2731
```

### Which degrees of freedom count?

The final fit used 128 samples and estimated **five** parameters, including both times. This leaves 123 degrees of freedom. A fit with two times fixed by an external measurement would instead estimate three parameters and leave 125.

The check verifies the amplitudes, pedestal and weighted residual sum at the reported times. It does not prove that the search found every pulse or the global minimum. As the two times approach each other, the template columns become nearly identical and the individual scales become poorly constrained.
