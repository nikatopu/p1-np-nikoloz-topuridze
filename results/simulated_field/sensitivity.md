# Sensitivity analysis for `simulated_field`

### E1. Random errors in the data (300 Monte Carlo trials each)

| batch | method | perturbed | level | mean abs lat err (°) | std lat (°) | mean abs lon err (°) | std lon (°) |
|---|---|---|---|---|---|---|---|
| equispaced | spline | time | ±0.5 min | 0.0080 | 0.0008 | 0.283 | 0.088 |
| equispaced | spline | time | ±1.0 min | 0.0084 | 0.0017 | 0.282 | 0.171 |
| equispaced | spline | time | ±2.0 min | 0.0096 | 0.0038 | 0.381 | 0.369 |
| equispaced | spline | length | σ=0.2 cm | 0.0370 | 0.0442 | 0.748 | 0.985 |
| equispaced | spline | length | σ=0.5 cm | 0.0846 | 0.0964 | 1.552 | 1.997 |
| equispaced | spline | length | σ=1.0 cm | 0.1841 | 0.1877 | 2.496 | 3.186 |
| equispaced | barycentric | time | ±0.5 min | 0.0077 | 0.0007 | 0.236 | 0.102 |
| equispaced | barycentric | time | ±1.0 min | 0.0080 | 0.0015 | 0.265 | 0.190 |
| equispaced | barycentric | time | ±2.0 min | 0.0093 | 0.0038 | 0.384 | 0.385 |
| equispaced | barycentric | length | σ=0.2 cm | 0.0345 | 0.0429 | 0.775 | 0.948 |
| equispaced | barycentric | length | σ=0.5 cm | 0.0851 | 0.0965 | 1.686 | 2.160 |
| equispaced | barycentric | length | σ=1.0 cm | 0.2346 | 0.2928 | 3.746 | 5.874 |
| equispaced | lsq | time | ±0.5 min | 0.0046 | 0.0049 | 0.192 | 0.065 |
| equispaced | lsq | time | ±1.0 min | 0.0081 | 0.0097 | 0.202 | 0.125 |
| equispaced | lsq | time | ±2.0 min | 0.0152 | 0.0185 | 0.258 | 0.254 |
| equispaced | lsq | length | σ=0.2 cm | 0.0233 | 0.0291 | 0.229 | 0.216 |
| equispaced | lsq | length | σ=0.5 cm | 0.0536 | 0.0683 | 0.444 | 0.513 |
| equispaced | lsq | length | σ=1.0 cm | 0.1170 | 0.1445 | 0.941 | 1.175 |
| chebyshev | spline | time | ±0.5 min | 0.0523 | 0.0020 | 0.229 | 0.216 |
| chebyshev | spline | time | ±1.0 min | 0.0516 | 0.0041 | 0.455 | 0.581 |
| chebyshev | spline | time | ±2.0 min | 0.0490 | 0.0086 | 0.963 | 1.214 |
| chebyshev | spline | length | σ=0.2 cm | 0.0517 | 0.0404 | 1.477 | 1.806 |
| chebyshev | spline | length | σ=0.5 cm | 0.0744 | 0.0932 | 2.301 | 2.751 |
| chebyshev | spline | length | σ=1.0 cm | 0.1561 | 0.1796 | 2.961 | 3.532 |
| chebyshev | barycentric | time | ±0.5 min | 0.0526 | 0.0026 | 0.250 | 0.293 |
| chebyshev | barycentric | time | ±1.0 min | 0.0518 | 0.0050 | 0.498 | 0.600 |
| chebyshev | barycentric | time | ±2.0 min | 0.0484 | 0.0096 | 0.944 | 1.144 |
| chebyshev | barycentric | length | σ=0.2 cm | 0.0513 | 0.0418 | 1.192 | 1.461 |
| chebyshev | barycentric | length | σ=0.5 cm | 0.0836 | 0.1066 | 2.254 | 2.751 |
| chebyshev | barycentric | length | σ=1.0 cm | 0.1632 | 0.1979 | 3.158 | 3.755 |
| chebyshev | lsq | time | ±0.5 min | 0.0090 | 0.0060 | 0.366 | 0.072 |
| chebyshev | lsq | time | ±1.0 min | 0.0114 | 0.0118 | 0.359 | 0.141 |
| chebyshev | lsq | time | ±2.0 min | 0.0206 | 0.0244 | 0.377 | 0.276 |
| chebyshev | lsq | length | σ=0.2 cm | 0.0260 | 0.0306 | 0.376 | 0.242 |
| chebyshev | lsq | length | σ=0.5 cm | 0.0646 | 0.0802 | 0.593 | 0.615 |
| chebyshev | lsq | length | σ=1.0 cm | 0.1326 | 0.1625 | 1.056 | 1.269 |

### E2. Error in the measured stick height (spline)

| batch | height error (cm) | latitude | latitude error (°) |
|---|---|---|---|
| equispaced | -2 | 42.634 | +0.917 |
| equispaced | -1 | 42.170 | +0.453 |
| equispaced | -0.5 | 41.939 | +0.222 |
| equispaced | +0 | 41.709 | -0.008 |
| equispaced | +0.5 | 41.480 | -0.237 |
| equispaced | +1 | 41.252 | -0.465 |
| equispaced | +2 | 40.798 | -0.919 |
| chebyshev | -2 | 42.693 | +0.976 |
| chebyshev | -1 | 42.229 | +0.513 |
| chebyshev | -0.5 | 41.999 | +0.282 |
| chebyshev | +0 | 41.769 | +0.052 |
| chebyshev | +0.5 | 41.540 | -0.176 |
| chebyshev | +1 | 41.313 | -0.404 |
| chebyshev | +2 | 40.860 | -0.857 |

### E3. Number of photos (subsets of the dense set)

| times | method | photos | interp. max err (cm) | abs lat err (°) | abs lon err (°) |
|---|---|---|---|---|---|
| equispaced | spline | 5 | 1.24 | 0.028 | 0.345 |
| equispaced | barycentric | 5 | 0.822 | 0.0246 | 0.146 |
| equispaced | lsq | 5 | 0.822 | 0.0246 | 0.146 |
| equispaced | spline | 10 | 0.76 | 0.0419 | 1.51 |
| equispaced | barycentric | 10 | 2.04 | 0.0398 | 1.46 |
| equispaced | lsq | 10 | 0.858 | 0.0101 | 0.0535 |
| equispaced | spline | 15 | 0.91 | 0.0191 | 1.76 |
| equispaced | barycentric | 15 | 7.75 | 0.0215 | 2 |
| equispaced | lsq | 15 | 0.695 | 0.00492 | 0.182 |
| equispaced | spline | 25 | 0.748 | 0.0219 | 2.14 |
| equispaced | barycentric | 25 | 4.12e+03 | 25.6 | 22 |
| equispaced | lsq | 25 | 0.664 | 0.0102 | 0.043 |
| equispaced | spline | 37 | 1.42e-14 | 0.0201 | 2.69 |
| equispaced | barycentric | 37 | 0 | 153 | 24.7 |
| equispaced | lsq | 37 | 0.48 | 0.0133 | 0.013 |
| chebyshev | spline | 5 | 0.73 | 0.0203 | 0.163 |
| chebyshev | barycentric | 5 | 0.61 | 0.0159 | 0.0723 |
| chebyshev | lsq | 5 | 0.61 | 0.0159 | 0.0723 |
| chebyshev | spline | 10 | 0.803 | 0.0378 | 0.785 |
| chebyshev | barycentric | 10 | 0.944 | 0.0336 | 0.862 |
| chebyshev | lsq | 10 | 0.732 | 0.0142 | 0.311 |
| chebyshev | spline | 15 | 0.541 | 0.00964 | 0.766 |
| chebyshev | barycentric | 15 | 0.552 | 0.0246 | 0.573 |
| chebyshev | lsq | 15 | 0.497 | 0.0408 | 0.119 |
| chebyshev | spline | 23 | 0.34 | 0.0224 | 2.55 |
| chebyshev | barycentric | 23 | 0.368 | 0.0172 | 3 |
| chebyshev | lsq | 23 | 0.485 | 0.0215 | 0.0202 |
| chebyshev | spline | 31 | 0.463 | 0.0222 | 2.19 |
| chebyshev | barycentric | 31 | 0.695 | 152 | 24.6 |
| chebyshev | lsq | 31 | 0.477 | 0.0126 | 0.00032 |

### E4. Image quality and detector settings (equispaced batch, spline)

| case | length RMS err (cm) | length max err (cm) | lat err (°) | lon err (°) |
|---|---|---|---|---|
| baseline | 0.205 | 0.488 | -0.0079 | -0.283 |
| noise σ=0.02 | 0.205 | 0.460 | -0.0546 | +0.092 |
| noise σ=0.05 | 0.212 | 0.436 | -0.0621 | +0.360 |
| noise σ=0.1 | 0.218 | 0.471 | -0.1089 | +0.282 |
| k = 2 | 16.988 | 25.081 | +0.2425 | +11.664 |
| k = 4 | 0.204 | 0.485 | -0.0075 | -0.276 |
| blur σ = 0.0 | 0.330 | 0.717 | -0.1658 | +0.098 |
| blur σ = 2.5 | 0.165 | 0.247 | -0.0590 | -0.260 |

### E5a. float32 vs float64 (same data)

| batch | method | noon difference (s) | lat difference (°) | lon difference (°) |
|---|---|---|---|---|
| equispaced | spline | 0.006 | 1.60e-06 | 2.49e-05 |
| equispaced | barycentric | 0.038 | 2.38e-07 | 1.58e-04 |
| equispaced | lsq | 0.001 | 4.92e-07 | 4.88e-06 |
| chebyshev | spline | 4.083 | 9.09e-06 | 1.70e-02 |
| chebyshev | barycentric | 1.119 | 1.46e-07 | 4.66e-03 |
| chebyshev | lsq | 0.001 | 6.39e-07 | 2.44e-06 |

### E5b. Vandermonde system (equispaced nodes in time)

| nodes | cond(V), raw hours | cond(V), scaled | max diff to barycentric, raw (cm) | scaled (cm) |
|---|---|---|---|---|
| 4 | 7.75e+06 | 8.01e+00 | 2.42e-13 | 5.68e-14 |
| 10 | 2.02e+19 | 4.63e+03 | 1.72e-03 | 2.27e-13 |
| 16 | 6.04e+27 | 3.28e+06 | 4.94e+01 | 6.44e-09 |
| 22 | 6.96e+34 | 2.50e+09 | 3.59e+02 | 2.44e-06 |
| 30 | 1.07e+43 | 1.84e+13 | 1.40e+05 | 6.54e+00 |

### E6. Central-difference step size (spline, equispaced batch)

| h (hours) | derivative error at 12:00 (cm/h) | noon error (s) |
|---|---|---|
| 1e-1 | 8.68e-02 | 1.02 |
| 1e-2 | 8.68e-04 | 0.0739 |
| 1e-3 | 8.68e-06 | 0.000739 |
| 1e-4 | 8.67e-08 | 7.38e-06 |
| 1e-5 | 4.21e-10 | 3.28e-08 |
| 1e-6 | 1.17e-08 | 7.2e-07 |
| 1e-7 | 6.14e-08 | 1.39e-05 |
| 1e-8 | 1.08e-06 | 0.00019 |
| 1e-9 | 3.19e-06 | 0.000322 |
| 1e-10 | 1.81e-05 | 0.000893 |
| 1e-11 | 2.66e-04 | 0.2 |
| 1e-12 | 5.95e-03 | 0.303 |
| 1e-13 | 4.86e-02 | 1.02 |

### E7. Least-squares degree: error without noise, and spread with length noise σ = 0.5 cm (200 trials)

| batch | method | lat err, no noise (°) | lon err, no noise (°) | std lat (°) | std lon (°) | RMS lon err (°) |
|---|---|---|---|---|---|---|
| equispaced | lsq, degree 2 | -0.0610 | +0.005 | 0.0571 | 0.172 | 0.172 |
| equispaced | lsq, degree 3 | -0.0457 | -0.446 | 0.0528 | 0.422 | 0.651 |
| equispaced | lsq, degree 4 | +0.0025 | -0.187 | 0.0709 | 0.565 | 0.580 |
| equispaced | lsq, degree 5 | +0.0035 | -0.219 | 0.0685 | 0.784 | 0.832 |
| equispaced | lsq, degree 6 | -0.0215 | -0.538 | 0.0775 | 1.007 | 1.064 |
| equispaced | lsq, degree 7 | -0.0107 | -0.927 | 0.0860 | 1.350 | 1.732 |
| equispaced | lsq, degree 8 | +0.0049 | -0.548 | 0.0841 | 1.907 | 1.927 |
| equispaced | spline | -0.0079 | -0.283 | 0.1024 | 2.085 | 2.113 |
| equispaced | barycentric | -0.0076 | -0.245 | 0.0999 | 2.136 | 2.154 |
| chebyshev | lsq, degree 2 | -0.0562 | +0.138 | 0.0584 | 0.171 | 0.225 |
| chebyshev | lsq, degree 3 | -0.0500 | -0.018 | 0.0633 | 0.417 | 0.420 |
| chebyshev | lsq, degree 4 | +0.0086 | +0.365 | 0.0740 | 0.708 | 0.808 |
| chebyshev | lsq, degree 5 | +0.0129 | +0.267 | 0.0799 | 0.935 | 0.981 |
| chebyshev | lsq, degree 6 | +0.0136 | +0.281 | 0.0903 | 1.326 | 1.421 |
| chebyshev | lsq, degree 7 | +0.0092 | +0.366 | 0.0985 | 1.456 | 1.475 |
| chebyshev | lsq, degree 8 | +0.0157 | +0.707 | 0.0949 | 1.958 | 2.054 |
| chebyshev | spline | +0.0524 | -0.206 | 0.1013 | 2.888 | 2.977 |
| chebyshev | barycentric | +0.0529 | +0.074 | 0.0982 | 2.633 | 2.664 |
