# PyFiberModes performance benchmarks

Install `.[benchmarking]` and run:

```bash
pytest benchmarks --benchmark-only
```

The suite measures stable public operations rather than private implementation
details, allowing results to be compared between commits with
`pytest-benchmark compare`.

## SciPy dependency change

The baseline used SciPy for overlap assignment and imported its optimizer
at startup. The updated build uses native maximum-weight assignment and
loads SciPy only for optional features. Median fresh-process import time
fell from 1,332 ms to 842 ms. Warmed solver times were similar.

| Workload | Baseline median (ms) | Updated median (ms) | Updated IQR (ms) |
|---|---:|---:|---:|
| Import PyFiberModes | 1332 | 842 | 22.7 |
| Three-mode overlap tracking, five wavelengths | 7.168 | 7.081 | 0.027 |
| Radial LP01 solve | 0.901 | 0.888 | 0.004 |
| Fresh six-component field | 1.878 | 1.859 | 0.008 |
| Constant coupling, 51 positions | 0.113 | 0.110 | 0.001 |
| Automatic discovery, 21 wavelengths | 1.674 | 1.665 | 0.006 |
| Spectral grid, one worker | 70.176 | 71.012 | 1.905 |
| Spectral grid, two workers | 35.550 | 35.483 | 0.018 |
| Spectral grid, four workers | 18.494 | 18.503 | 0.048 |

The spectral grid covers LP01, HE11 and TE01 at 128 wavelengths from
800 to 1000 nm. Effective index, group index, dispersion and status
matched exactly across builds and worker counts. Tracked effective
indices also matched across builds. The one-worker run had eight rounds
and a high outlier. Small timing differences may reflect system load.

Measurements used macOS arm64, CPython 3.13.7, Apple Clang 17,
CMake Release (`-O3 -DNDEBUG`), NumPy 2.2.6, TypedUnit 0.6.0 and
SciPy 1.16.2. Fresh imports used nine new processes per build after
one warmup pair, alternating build order. The timer surrounded only
`import PyFiberModes`. Warmed benchmarks ran separately for each build
with pytest-benchmark 5.3.1. IQR is the difference between the third and
first quartiles. Use these local measurements as a reference only.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -o addopts= benchmarks --benchmark-only --benchmark-warmup=on \
    --benchmark-min-rounds=7 --benchmark-max-time=0.5
```

## Native engine migration

Local medians and interquartile ranges in milliseconds, using the setup above.
The baseline already used native root solving and overlap assignment. The new
build also runs the tracking loop and owns the modal caches in C++.

| Workload | Previous median (IQR) | Native engine median (IQR) |
| --- | ---: | ---: |
| Overlap tracking | 7.081 (0.027) | 4.695 (0.017) |
| Cached effective index | 0.00850 (0.00021) | 0.00742 (0.00013) |
| Fresh field | 1.859 (0.008) | 1.977 (0.008) |
| Spectral grid, four workers | 18.503 (0.048) | 18.538 (0.135) |

Tracking time fell by 34%. Fresh field construction took 6% longer.
These measurements came from separate runs on a single machine.
