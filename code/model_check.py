"""Model check: the inverse formulas applied to the EXACT shadow curve (no photos, no noise).

The forward model (astro.shadow_of_stick) gives the true shadow length at any time.
Its minimum is found with the same find_min as the pipeline, and the latitude and
longitude formulas are applied to it. Whatever error remains is caused by the model
itself, not by the measurements:
  - latitude: should be recovered almost exactly (tests the declination formula and
    the inverse latitude formula),
  - longitude: small bias, because the declination changes during the day, so the
    shortest shadow is not exactly at hour angle 0 (true solar noon).

Usage: python code/model_check.py --data data/synthetic
Writes results/<data name>/model_check.md.
"""
import argparse
import os

import numpy as np

import astro
import dataio
from interp import central_diff, find_min

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))


def true_solar_noon(doy, lon, utc_offset):
    """Clock time (h) when the hour angle is 0: 60 t + EoT(t) + 4 lon - 60 UTC = 720 (fixed point)."""
    t = 12.0
    for _ in range(20):
        t = (720.0 - astro.equation_of_time(doy, t - utc_offset) - 4.0 * lon + 60.0 * utc_offset) / 60.0
    return float(t)


def check(cfg):
    doy = astro.day_of_year(cfg["date"])
    H, lat0, lon0, utc = cfg["stick_height_cm"], cfg["true_lat"], cfg["true_lon"], cfg["utc_offset"]
    f = lambda t: astro.shadow_of_stick(H, lat0, lon0, doy, np.asarray(t, dtype=float), utc)[0]
    df = lambda t: central_diff(f, t, 1e-5)
    noon, Lmin, _ = find_min(f, df, 11.5, 14.5)
    lat = float(astro.latitude_from_noon(H, Lmin, doy, noon, utc))
    lon = float(astro.longitude_from_noon(noon, doy, utc))
    t_ha0 = true_solar_noon(doy, lon0, utc)
    ddec = (astro.declination(doy, noon + 1 - utc) - astro.declination(doy, noon - 1 - utc)) / 2
    return {"noon": noon, "t_ha0": t_ha0, "Lmin": Lmin, "lat_err": lat - lat0,
            "lon_err": lon - lon0, "ddec_per_h": float(ddec)}


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--data", default=os.path.join(ROOT, "data", "synthetic"))
    p.add_argument("--out", default=None)
    a = p.parse_args(argv)
    name = os.path.basename(os.path.normpath(a.data))
    out = a.out or os.path.join(ROOT, "results", name)
    os.makedirs(out, exist_ok=True)
    cfg = dataio.load_config(a.data)
    r = check(cfg)
    fmt = lambda h: f"{int(h)}:{int(h * 60 % 60):02d}:{h * 3600 % 60:06.3f}"
    lines = [
        f"# Model check for `{name}` (exact shadow curve, no noise)", "",
        f"Date {cfg['date']}, stick {cfg['stick_height_cm']} cm, true position "
        f"{cfg['true_lat']} N, {cfg['true_lon']} E.", "",
        "| quantity | value |", "|---|---|",
        f"| time of shortest shadow | {fmt(r['noon'])} |",
        f"| true solar noon (hour angle 0) | {fmt(r['t_ha0'])} |",
        f"| difference | {(r['noon'] - r['t_ha0']) * 3600:+.2f} s |",
        f"| shortest shadow | {r['Lmin']:.4f} cm |",
        f"| declination change | {r['ddec_per_h']:+.5f} ° per hour |",
        f"| latitude error from the inverse formula | {r['lat_err']:+.1e} ° |",
        f"| longitude error from the inverse formula | {r['lon_err']:+.4f} ° |", "",
        "The latitude error is negligible. The longitude error is a bias of the model: the "
        "declination changes during the day, so the shortest shadow does not occur exactly "
        "at hour angle 0, and 1 s of time is 1/240 ° of longitude.",
    ]
    with open(os.path.join(out, "model_check.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
