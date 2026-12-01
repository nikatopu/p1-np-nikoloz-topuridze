# Model check for `simulated_field` (exact shadow curve, no noise)

Date 2026-12-01, stick 50.0 cm, true position 41.7167 N, 44.7833 E.

| quantity | value |
|---|---|
| time of shortest shadow | 12:49:58.691 |
| true solar noon (hour angle 0) | 12:50:06.612 |
| difference | -7.92 s |
| shortest shadow | 99.7897 cm |
| declination change | -0.00670 ° per hour |
| latitude error from the inverse formula | +7.4e-06 ° |
| longitude error from the inverse formula | +0.0330 ° |

The latitude error is negligible. The longitude error is a bias of the model: the declination changes during the day, so the shortest shadow does not occur exactly at hour angle 0, and 1 s of time is 1/240 ° of longitude.
