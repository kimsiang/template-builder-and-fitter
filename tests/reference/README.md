# Shared regression data for Python and C++

These four **synthetic** waveforms use the supplied calibration. The tests
compare seeded fits against the original 2016 fitter by Aaron Fienberg.
Both implementations check the pulse parameters, the common pedestal,
reduced χ², the full covariance matrix and all normalized residuals.
Python also reconstructs the expected model from the original residuals.
Automatic pulse selection is outside this comparison.

The [C++ tests](../../cpp/README.md#validation) and the Python tests use the
[same portable calibration](../../pulsefit/data/masterSpline.csv) and the
reference numbers recorded before the standalone rewrite. Neither test
suite needs the original software or a ROOT installation.
Run the Python checks from the repository root using Python 3.10 or later.

```sh
python3 examples/generate_traces.py --check
python3 -m unittest -v tests.test_regression
```

The generator and tests use only the Python standard library and bundled
files. To write fresh copies of the input waveforms, use
`python3 examples/generate_traces.py --output regenerated`. The original
fit results stay fixed as independent test data.

## Synthetic traces

Each file in `examples/traces` has columns `time,value,sigma`, in samples,
ADC counts and ADC counts respectively. The injected time shifts the template
origin. Scale multiplies the full template without peak normalization.

| Trace | RNG seed | Pedestal | Noise σ | Injected times | Signed scales | Fit seeds |
|---|---:|---:|---:|---:|---:|---:|
| positive | 7101 | 100 | 1.65 | 30.25 | 1300 | 30 |
| negative | 7102 | −1470 | 1.50 | 33.7 | −1160 | 34 |
| overlap | 7103 | 125 | 1.65 | 28.25, 33.65 | 1600, 630 | 28, 34 |
| gapped | 7104 | 203 | varying | 32.3 | 2000 | 32 |

For 128 sample times starting at zero, the generator evaluates the
`masterSpline` cubic coefficients directly, independently of the fitter's
interpolation grid. It uses zero outside the open support, adds independent
Gaussian noise to the signal plus pedestal and rounds the result to the
nearest integer. Sigma is the noise before rounding. The gapped case cycles
through 1.1, 1.5, 2.2 and 1.7, then drops samples 12, 31–33, 57–58 and 92.

## Provenance of expected values

The saved results came from the unmodified `TemplateFitter.cxx` and
`TemplateFitter.hh` in the [archived source](https://github.com/kimsiang/template-builder-and-fitter/tree/cd1b66844948f9758613be055f809f8f9785a18e/cpp/original/template_fitter/src). The reference run loaded
`masterSpline` from `fitTemplate.root` with ROOT 6.42.02 and passed the
spline to the original fitter. It sampled 50,000 uniformly spaced points
from −20.5 through 79.4, matching `TemplateFit_module.cc`. The time-step
tolerance was 0.0001 sample and the iteration limit was 200. The run used
GCC 14.2 and Eigen 3.4.0.

All four reference fits converged. An independent evaluation of the stored
cubic coefficients supplied to the original fitter's array interface gave
byte-identical reference files. Both implementations allow absolute or relative
differences up to 10⁻¹⁰ for floating-point arithmetic.

On CPython 3.12.16 the largest absolute differences across the four cases
were as follows. The reconstructed model uses the reference residuals and
the input data. The values below describe numerical agreement on the
fixtures. They do not estimate experimental resolution.

| Quantity | Values checked | Maximum absolute difference |
|---|---:|---:|
| Time (samples) | 5 | 0 |
| Signed scale | 5 | 1.32 × 10⁻¹¹ |
| Pedestal (ADC counts) | 4 | 3.64 × 10⁻¹² |
| Reduced χ² | 4 | 5.77 × 10⁻¹⁵ |
| Covariance entries | 52 | 1.42 × 10⁻¹⁴ |
| Normalized residuals | 505 | 2.61 × 10⁻¹² |
| Reconstructed model (ADC counts) | 505 | 4.09 × 10⁻¹² |

## Reference format

Each matching `.txt` contains whitespace-separated numbers in this order.

1. Pulse count *P* and sample count *N*.
2. *P* initial time guesses.
3. *P* fitted times in seed order.
4. *P* signed fitted scales.
5. Pedestal and reduced χ², with *N* − 2*P* − 1 degrees of freedom.
6. The full (2*P* + 1) × (2*P* + 1) covariance, one row per line. Parameters
   are all times, then all scales, then the pedestal.
7. A final line of *N* residuals, each equal to (data − model) / σ.

### Original file checksums (SHA-256)

```text
397e664d4435cf9fef9c8971b80baa607b6f3ffa7def29ebbad62f5c7ac56bce  TemplateFitter.cxx
75d07715863bcdd71c2d5604d7a036c3b6d34fea85d520e819c94f4442596dc4  TemplateFitter.hh
a33bccfc843e11c6a96245ec6d1531bf122342d81ea6f8a5005ccf427384ffd1  fitTemplate.root
```
