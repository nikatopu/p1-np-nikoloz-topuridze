# Results for `simulated_field`

Date 2026-12-01, stick 50.0 cm, reference latitude 41.7167 N, longitude 44.7833 E.

| batch | method | photos | solar noon | shortest shadow (cm) | latitude | error | longitude | error | max err vs dense (cm) | RMS err vs dense (cm) |
|---|---|---|---|---|---|---|---|---|---|---|
| equispaced | spline | 10 | 12:51:14 | 99.756 | 41.709 | -0.008 | 44.501 | -0.283 | 0.782 | 0.308 |
| equispaced | barycentric | 10 | 12:51:05 | 99.757 | 41.709 | -0.008 | 44.539 | -0.245 | 1.908 | 0.509 |
| equispaced | lsq | 10 | 12:50:52 | 99.801 | 41.719 | +0.003 | 44.596 | -0.187 | 0.745 | 0.291 |
| chebyshev | spline | 10 | 12:50:56 | 100.018 | 41.769 | +0.052 | 44.577 | -0.206 | 0.517 | 0.219 |
| chebyshev | barycentric | 10 | 12:49:49 | 100.020 | 41.770 | +0.053 | 44.857 | +0.073 | 0.609 | 0.242 |
| chebyshev | lsq | 10 | 12:48:39 | 99.826 | 41.725 | +0.009 | 45.148 | +0.365 | 0.453 | 0.213 |
| dense | spline | 37 | 13:00:52 | 99.882 | 41.737 | +0.020 | 42.095 | -2.689 | - | - |
| dense | barycentric | 37 | 14:28:48 | -1212790.639 | -111.679 | -153.395 | 20.117 | -24.666 | - | - |
| dense | lsq | 37 | 12:50:10 | 99.847 | 41.730 | +0.013 | 44.770 | -0.013 | - | - |

Note: dense/barycentric: the interpolant dips far below the data, so its minimum is meaningless (high-degree polynomial oscillation, the Runge phenomenon).

Shadow measurement error against the true lengths (synthetic data):

| batch | max (cm) | RMS (cm) | mean (cm) |
|---|---|---|---|
| equispaced | 0.488 | 0.205 | -0.022 |
| chebyshev | 0.287 | 0.196 | +0.076 |
| dense | 0.590 | 0.237 | +0.081 |
