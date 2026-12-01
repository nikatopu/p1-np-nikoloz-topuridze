# Results for `synthetic`

Date 2026-11-25, stick 50.0 cm, reference latitude 41.7167 N, longitude 44.7833 E.

| batch | method | photos | solar noon | shortest shadow (cm) | latitude | error | longitude | error | max err vs dense (cm) | RMS err vs dense (cm) |
|---|---|---|---|---|---|---|---|---|---|---|
| equispaced | spline | 10 | 12:48:30 | 95.454 | 41.771 | +0.054 | 44.689 | -0.094 | 0.412 | 0.166 |
| equispaced | barycentric | 10 | 12:48:04 | 95.452 | 41.770 | +0.054 | 44.799 | +0.016 | 0.802 | 0.271 |
| equispaced | lsq | 10 | 12:48:51 | 95.420 | 41.762 | +0.046 | 44.602 | -0.182 | 0.414 | 0.148 |
| chebyshev | spline | 10 | 12:47:12 | 95.227 | 41.715 | -0.002 | 45.012 | +0.229 | 0.260 | 0.119 |
| chebyshev | barycentric | 10 | 12:46:31 | 95.230 | 41.716 | -0.001 | 45.183 | +0.399 | 0.255 | 0.121 |
| chebyshev | lsq | 10 | 12:48:19 | 95.302 | 41.733 | +0.017 | 44.734 | -0.049 | 0.302 | 0.095 |
| dense | spline | 37 | 12:52:15 | 95.225 | 41.714 | -0.003 | 43.752 | -1.031 | - | - |
| dense | barycentric | 37 | 11:31:06 | -3392733.570 | -110.571 | -152.288 | 64.034 | +19.251 | - | - |
| dense | lsq | 37 | 12:48:13 | 95.275 | 41.727 | +0.010 | 44.760 | -0.023 | - | - |

Note: dense/barycentric: the interpolant dips far below the data, so its minimum is meaningless (high-degree polynomial oscillation, the Runge phenomenon).

Shadow measurement error against the true lengths (synthetic data):

| batch | max (cm) | RMS (cm) | mean (cm) |
|---|---|---|---|
| equispaced | 0.235 | 0.150 | +0.096 |
| chebyshev | 0.233 | 0.141 | +0.080 |
| dense | 0.246 | 0.121 | +0.067 |
