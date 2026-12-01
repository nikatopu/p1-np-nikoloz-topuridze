# Sensitivity analysis for `synthetic`

### E1. Random errors in the data (300 Monte Carlo trials each)

| batch | method | perturbed | level | mean abs lat err (°) | std lat (°) | mean abs lon err (°) | std lon (°) |
|---|---|---|---|---|---|---|---|
| equispaced | spline | time | ±0.5 min | 0.0541 | 0.0006 | 0.107 | 0.086 |
| equispaced | spline | time | ±1.0 min | 0.0539 | 0.0012 | 0.157 | 0.175 |
| equispaced | spline | time | ±2.0 min | 0.0526 | 0.0032 | 0.311 | 0.367 |
| equispaced | spline | length | σ=0.2 cm | 0.0529 | 0.0460 | 0.850 | 1.163 |
| equispaced | spline | length | σ=0.5 cm | 0.0810 | 0.1029 | 1.690 | 2.156 |
| equispaced | spline | length | σ=1.0 cm | 0.1683 | 0.1946 | 2.664 | 3.376 |
| equispaced | barycentric | time | ±0.5 min | 0.0535 | 0.0008 | 0.083 | 0.098 |
| equispaced | barycentric | time | ±1.0 min | 0.0533 | 0.0016 | 0.150 | 0.184 |
| equispaced | barycentric | time | ±2.0 min | 0.0522 | 0.0033 | 0.301 | 0.377 |
| equispaced | barycentric | length | σ=0.2 cm | 0.0562 | 0.0466 | 0.860 | 1.161 |
| equispaced | barycentric | length | σ=0.5 cm | 0.0833 | 0.1029 | 1.893 | 2.460 |
| equispaced | barycentric | length | σ=1.0 cm | 0.2414 | 0.3579 | 4.273 | 6.354 |
| equispaced | lsq | time | ±0.5 min | 0.0459 | 0.0050 | 0.187 | 0.066 |
| equispaced | lsq | time | ±1.0 min | 0.0449 | 0.0101 | 0.198 | 0.126 |
| equispaced | lsq | time | ±2.0 min | 0.0452 | 0.0192 | 0.259 | 0.259 |
| equispaced | lsq | length | σ=0.2 cm | 0.0490 | 0.0308 | 0.243 | 0.243 |
| equispaced | lsq | length | σ=0.5 cm | 0.0688 | 0.0719 | 0.497 | 0.582 |
| equispaced | lsq | length | σ=1.0 cm | 0.1256 | 0.1527 | 1.047 | 1.314 |
| chebyshev | spline | time | ±0.5 min | 0.0019 | 0.0007 | 0.236 | 0.084 |
| chebyshev | spline | time | ±1.0 min | 0.0023 | 0.0014 | 0.250 | 0.168 |
| chebyshev | spline | time | ±2.0 min | 0.0034 | 0.0037 | 0.364 | 0.359 |
| chebyshev | spline | length | σ=0.2 cm | 0.0384 | 0.0480 | 0.476 | 0.595 |
| chebyshev | spline | length | σ=0.5 cm | 0.0878 | 0.1083 | 1.266 | 1.740 |
| chebyshev | spline | length | σ=1.0 cm | 0.1791 | 0.2022 | 2.226 | 2.929 |
| chebyshev | barycentric | time | ±0.5 min | 0.0011 | 0.0005 | 0.400 | 0.127 |
| chebyshev | barycentric | time | ±1.0 min | 0.0017 | 0.0013 | 0.417 | 0.258 |
| chebyshev | barycentric | time | ±2.0 min | 0.0041 | 0.0044 | 0.554 | 0.511 |
| chebyshev | barycentric | length | σ=0.2 cm | 0.0381 | 0.0471 | 0.609 | 0.673 |
| chebyshev | barycentric | length | σ=0.5 cm | 0.1011 | 0.1256 | 1.416 | 1.860 |
| chebyshev | barycentric | length | σ=1.0 cm | 0.1877 | 0.2218 | 2.474 | 3.128 |
| chebyshev | lsq | time | ±0.5 min | 0.0166 | 0.0060 | 0.068 | 0.069 |
| chebyshev | lsq | time | ±1.0 min | 0.0167 | 0.0118 | 0.119 | 0.134 |
| chebyshev | lsq | time | ±2.0 min | 0.0234 | 0.0246 | 0.220 | 0.263 |
| chebyshev | lsq | length | σ=0.2 cm | 0.0308 | 0.0329 | 0.216 | 0.255 |
| chebyshev | lsq | length | σ=0.5 cm | 0.0702 | 0.0862 | 0.521 | 0.647 |
| chebyshev | lsq | length | σ=1.0 cm | 0.1425 | 0.1740 | 1.054 | 1.353 |

### E2. Error in the measured stick height (spline)

| batch | height error (cm) | latitude | latitude error (°) |
|---|---|---|---|
| equispaced | -2 | 42.721 | +1.004 |
| equispaced | -1 | 42.244 | +0.527 |
| equispaced | -0.5 | 42.007 | +0.290 |
| equispaced | +0 | 41.771 | +0.054 |
| equispaced | +0.5 | 41.536 | -0.181 |
| equispaced | +1 | 41.302 | -0.415 |
| equispaced | +2 | 40.837 | -0.880 |
| chebyshev | -2 | 42.666 | +0.950 |
| chebyshev | -1 | 42.189 | +0.472 |
| chebyshev | -0.5 | 41.951 | +0.234 |
| chebyshev | +0 | 41.715 | -0.002 |
| chebyshev | +0.5 | 41.480 | -0.237 |
| chebyshev | +1 | 41.245 | -0.471 |
| chebyshev | +2 | 40.780 | -0.937 |

### E3. Number of photos (subsets of the dense set)

| times | method | photos | interp. max err (cm) | abs lat err (°) | abs lon err (°) |
|---|---|---|---|---|---|
| equispaced | spline | 5 | 0.603 | 0.0192 | 0.317 |
| equispaced | barycentric | 5 | 0.27 | 0.0273 | 0.0347 |
| equispaced | lsq | 5 | 0.27 | 0.0273 | 0.0347 |
| equispaced | spline | 10 | 0.299 | 0.000546 | 0.29 |
| equispaced | barycentric | 10 | 1.3 | 0.00124 | 0.123 |
| equispaced | lsq | 10 | 0.215 | 0.0165 | 0.0149 |
| equispaced | spline | 15 | 0.278 | 0.00511 | 0.226 |
| equispaced | barycentric | 15 | 3.63 | 0.00507 | 0.213 |
| equispaced | lsq | 15 | 0.234 | 0.0156 | 0.0507 |
| equispaced | spline | 25 | 0.22 | 0.00334 | 0.13 |
| equispaced | barycentric | 25 | 3.33e+03 | 152 | 25 |
| equispaced | lsq | 25 | 0.191 | 0.0116 | 0.00011 |
| equispaced | spline | 37 | 1.42e-14 | 0.00298 | 1.03 |
| equispaced | barycentric | 37 | 0 | 152 | 19.3 |
| equispaced | lsq | 37 | 0.153 | 0.01 | 0.0229 |
| chebyshev | spline | 5 | 0.227 | 0.0221 | 0.309 |
| chebyshev | barycentric | 5 | 0.238 | 0.0289 | 0.0254 |
| chebyshev | lsq | 5 | 0.238 | 0.0289 | 0.0254 |
| chebyshev | spline | 10 | 0.224 | 0.00559 | 0.118 |
| chebyshev | barycentric | 10 | 0.22 | 0.00523 | 0.129 |
| chebyshev | lsq | 10 | 0.221 | 0.0119 | 0.0282 |
| chebyshev | spline | 15 | 0.275 | 0.0035 | 0.656 |
| chebyshev | barycentric | 15 | 0.309 | 0.000831 | 0.717 |
| chebyshev | lsq | 15 | 0.188 | 0.00145 | 0.00775 |
| chebyshev | spline | 23 | 0.187 | 0.00782 | 0.467 |
| chebyshev | barycentric | 23 | 0.181 | 0.00887 | 0.5 |
| chebyshev | lsq | 23 | 0.177 | 0.00727 | 0.0196 |
| chebyshev | spline | 29 | 0.227 | 0.00465 | 0.198 |
| chebyshev | barycentric | 29 | 2.07 | 146 | 19.2 |
| chebyshev | lsq | 29 | 0.148 | 0.0178 | 0.0237 |

### E4. Image quality and detector settings (equispaced batch, spline)

| case | length RMS err (cm) | length max err (cm) | lat err (°) | lon err (°) |
|---|---|---|---|---|
| baseline | 0.150 | 0.235 | +0.0542 | -0.094 |
| noise σ=0.02 | 0.160 | 0.286 | +0.0545 | -0.209 |
| noise σ=0.05 | 0.192 | 0.334 | +0.0546 | -0.082 |
| noise σ=0.1 | 0.238 | 0.420 | +0.0405 | +1.911 |
| k = 2 | 0.151 | 0.238 | +0.0543 | -0.124 |
| k = 4 | 0.150 | 0.221 | +0.0537 | -0.079 |
| blur σ = 0.0 | 0.370 | 0.553 | +0.0540 | +0.107 |
| blur σ = 2.5 | 0.057 | 0.100 | -0.0040 | -0.137 |

### E5a. float32 vs float64 (same data)

| batch | method | noon difference (s) | lat difference (°) | lon difference (°) |
|---|---|---|---|---|
| equispaced | spline | 0.011 | 3.77e-07 | 4.43e-05 |
| equispaced | barycentric | 3.252 | 9.85e-06 | 1.35e-02 |
| equispaced | lsq | 0.002 | 4.89e-09 | 9.03e-06 |
| chebyshev | spline | 0.000 | 8.62e-08 | 2.43e-07 |
| chebyshev | barycentric | 1.070 | 2.02e-06 | 4.46e-03 |
| chebyshev | lsq | 0.000 | 6.51e-07 | 5.37e-07 |

### E5b. Vandermonde system (equispaced nodes in time)

| nodes | cond(V), raw hours | cond(V), scaled | max diff to barycentric, raw (cm) | scaled (cm) |
|---|---|---|---|---|
| 4 | 7.73e+06 | 8.01e+00 | 1.71e-13 | 4.26e-14 |
| 10 | 7.52e+19 | 4.63e+03 | 2.06e-03 | 3.41e-13 |
| 16 | 3.92e+28 | 3.28e+06 | 1.21e+01 | 3.09e-10 |
| 22 | 3.33e+34 | 2.50e+09 | 1.59e+02 | 3.30e-07 |
| 30 | 5.11e+43 | 1.84e+13 | 1.83e+04 | 1.06e+00 |

### E6. Central-difference step size (spline, equispaced batch)

| h (hours) | derivative error at 12:00 (cm/h) | noon error (s) |
|---|---|---|
| 1e-1 | 8.50e-03 | 1.93 |
| 1e-2 | 8.50e-05 | 0.0439 |
| 1e-3 | 8.50e-07 | 0.000439 |
| 1e-4 | 8.56e-09 | 4.41e-06 |
| 1e-5 | 3.54e-11 | 2.92e-07 |
| 1e-6 | 8.49e-09 | 9.74e-07 |
| 1e-7 | 7.24e-08 | 1.72e-05 |
| 1e-8 | 9.22e-07 | 0.000145 |
| 1e-9 | 2.63e-06 | 0.00102 |
| 1e-10 | 5.24e-05 | 0.00781 |
| 1e-11 | 1.12e-03 | 0.00846 |
| 1e-12 | 3.25e-03 | 0.316 |
| 1e-13 | 1.75e-02 | 0.137 |

### E7. Least-squares degree: error without noise, and spread with length noise σ = 0.5 cm (200 trials)

| batch | method | lat err, no noise (°) | lon err, no noise (°) | std lat (°) | std lon (°) | RMS lon err (°) |
|---|---|---|---|---|---|---|
| equispaced | lsq, degree 2 | -0.0284 | +0.096 | 0.0609 | 0.190 | 0.216 |
| equispaced | lsq, degree 3 | -0.0022 | -0.515 | 0.0569 | 0.455 | 0.727 |
| equispaced | lsq, degree 4 | +0.0457 | -0.182 | 0.0754 | 0.633 | 0.644 |
| equispaced | lsq, degree 5 | +0.0471 | -0.216 | 0.0746 | 0.823 | 0.868 |
| equispaced | lsq, degree 6 | +0.0505 | -0.142 | 0.0808 | 1.280 | 1.282 |
| equispaced | lsq, degree 7 | +0.0617 | -0.390 | 0.0934 | 1.733 | 1.847 |
| equispaced | lsq, degree 8 | +0.0663 | -0.070 | 0.0903 | 2.041 | 2.041 |
| equispaced | spline | +0.0542 | -0.094 | 0.1049 | 2.259 | 2.259 |
| equispaced | barycentric | +0.0536 | +0.016 | 0.1031 | 2.397 | 2.408 |
| chebyshev | lsq, degree 2 | -0.0491 | +0.148 | 0.0626 | 0.187 | 0.245 |
| chebyshev | lsq, degree 3 | -0.0269 | -0.341 | 0.0682 | 0.451 | 0.585 |
| chebyshev | lsq, degree 4 | +0.0166 | -0.049 | 0.0797 | 0.747 | 0.747 |
| chebyshev | lsq, degree 5 | +0.0164 | -0.047 | 0.0862 | 0.964 | 0.964 |
| chebyshev | lsq, degree 6 | +0.0152 | -0.070 | 0.0965 | 1.367 | 1.378 |
| chebyshev | lsq, degree 7 | +0.0230 | -0.222 | 0.1050 | 1.672 | 1.692 |
| chebyshev | lsq, degree 8 | +0.0308 | +0.159 | 0.1011 | 2.142 | 2.144 |
| chebyshev | spline | -0.0018 | +0.229 | 0.1215 | 1.776 | 1.838 |
| chebyshev | barycentric | -0.0009 | +0.399 | 0.1101 | 1.713 | 1.745 |
