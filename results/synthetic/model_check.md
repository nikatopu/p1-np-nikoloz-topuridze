# Model check for `synthetic` (exact shadow curve, no noise)

Date 2026-11-25, stick 50.0 cm, true position 41.7167 N, 44.7833 E.

| quantity | value |
|---|---|
| time of shortest shadow | 12:47:57.545 |
| true solar noon (hour angle 0) | 12:48:07.274 |
| difference | -9.73 s |
| shortest shadow | 95.2346 cm |
| declination change | -0.00837 ° per hour |
| latitude error from the inverse formula | +1.1e-05 ° |
| longitude error from the inverse formula | +0.0405 ° |

The latitude error is negligible. The longitude error is a bias of the model: the declination changes during the day, so the shortest shadow does not occur exactly at hour angle 0, and 1 s of time is 1/240 ° of longitude.
