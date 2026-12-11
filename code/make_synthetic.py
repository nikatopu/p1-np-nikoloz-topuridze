"""Generate simulated top-down photos of a stick's shadow over Tbilisi.

The shadow follows the true sun position (astro.py), so the correct latitude,
longitude and shadow lengths are known exactly. Two profiles:

  synthetic        clean images, exact photo times: tests that the method is correct
  simulated_field  a stand-in for real photos: more sensor noise, stronger ground
                   texture, thin clouds that weaken the shadow, small camera shake,
                   and photo times recorded with up to +-30 s human error

Deterministic: fixed seeds. Usage: python code/make_synthetic.py [profile ...]
"""
import csv
import json
import os
import sys

import numpy as np
from PIL import Image

import astro

HERE = os.path.dirname(os.path.abspath(__file__))
W, H = 1600, 1200                         # image size in pixels

BASE_CFG = {
    "stick_height_cm": 50.0,
    "stick_radius_cm": 1.5,
    "cm_per_px": 0.12,
    "base_px": [800.0, 1120.0],
    "utc_offset": 4,
    "true_lat": 41.7167,
    "true_lon": 44.7833,
    "batches": ["equispaced", "chebyshev", "dense"],
    "reference_batch": "dense",
    "window": ["11:30", "14:30"],
}

PROFILES = {
    "synthetic": {"date": "2026-11-25", "seed": 2026, "sensor_noise": 0.012, "light": 0.03,
                  "darkness": (0.55, 0.55), "texture": 1.0, "stains": 4, "shake_px": 0.0,
                  "time_error_s": 0.0},
    "simulated_field": {"date": "2026-12-01", "seed": 1201, "sensor_noise": 0.03, "light": 0.06,
                        "darkness": (0.35, 0.55), "texture": 1.8, "stains": 8, "shake_px": 2.0,
                        "time_error_s": 30.0},
}


def schedules(n_nodes=10, a=11.5, b=14.5, dense_step_min=5):
    """Photo times in hours: equispaced, Chebyshev (cos) and a dense reference set.

    Chebyshev times: t_j = (a+b)/2 + (b-a)/2 cos((2j+1) pi / (2n)), j = 0..n-1, the zeros
    of the Chebyshev polynomial T_n moved from [-1, 1] to [a, b]. The error of polynomial
    interpolation at n nodes is
        f(t) - p(t) = f^(n)(xi) / n! * prod_j (t - t_j),
    and these nodes make max |prod_j (t - t_j)| on [a, b] as small as possible,
    2 ((b-a)/4)^n. They are denser near the ends, which stops the oscillations that
    equispaced nodes produce there (Runge phenomenon).
    Dense: one photo every 5 minutes from a to b (37 photos), the reference curve.
    """
    j = np.arange(n_nodes)
    cheb = np.sort((a + b) / 2 + (b - a) / 2 * np.cos((2 * j + 1) * np.pi / (2 * n_nodes)))
    return {
        "equispaced": np.linspace(a, b, n_nodes),
        "chebyshev": cheb,
        "dense": np.arange(a, b + 1e-9, dense_step_min / 60),
    }


def smooth_noise(rng, scale_px):
    """Low-frequency texture: a coarse random grid, bilinearly upsampled.

    Independent N(0, 1) values on a grid with one node every scale_px pixels, then
    bilinear interpolation to every pixel (the formula of imageproc.bilinear). The result
    is a smooth random field: neighbouring pixels are strongly correlated and its blobs
    are about scale_px wide. The grid has 2 extra nodes so that x0 + 1 and y0 + 1 exist.
    """
    gh, gw = H // scale_px + 2, W // scale_px + 2
    g = rng.normal(size=(gh, gw))
    ys = np.arange(H) / scale_px          # pixel positions in grid units
    xs = np.arange(W) / scale_px
    y0 = np.floor(ys).astype(int)
    x0 = np.floor(xs).astype(int)
    fy = (ys - y0)[:, None]               # fractional parts, shaped for broadcasting
    fx = (xs - x0)[None, :]
    return ((1 - fy) * (1 - fx) * g[y0][:, x0] + (1 - fy) * fx * g[y0][:, x0 + 1]
            + fy * (1 - fx) * g[y0 + 1][:, x0] + fy * fx * g[y0 + 1][:, x0 + 1])


def ground(rng, prof):
    """Bare ground: a beige colour times (1 + texture), plus a few darker elliptic stains.
    Texture: smooth noise at two scales (90 px blobs with amplitude 0.04 and 18 px blobs
    with amplitude 0.02), times the profile's texture strength."""
    base = np.array([0.74, 0.71, 0.66])
    tex = prof["texture"] * (0.04 * smooth_noise(rng, 90) + 0.02 * smooth_noise(rng, 18))
    img = base[None, None, :] * (1 + tex[..., None])
    yy, xx = np.mgrid[0:H, 0:W]
    for _ in range(prof["stains"]):          # stains and patches on the ground
        cx, cy = rng.uniform(100, W - 100), rng.uniform(100, H - 100)
        rx, ry = rng.uniform(40, 120), rng.uniform(30, 90)
        inside = ((xx - cx) / rx) ** 2 + ((yy - cy) / ry) ** 2 < 1   # inside the ellipse
        img[inside] *= rng.uniform(0.86, 0.95)                        # 5 to 14 % darker
    return img


def render(clock, ground_img, rng, cfg, prof):
    """One simulated photo at clock time `clock`; returns (image, true shadow length in cm).

    Geometry: the camera looks straight down, north at the top of the image, cm_per_px cm
    per pixel, stick base at base_px. Pixel (x, y) shows the ground point
        east = (x - bx) cpp,   north = -(y - by) cpp     (image y grows towards the south).
    Shadow: the sun model gives the true length L and the unit direction d = (de, dn).
    The stick has radius r, so its shadow is the set of ground points within distance r
    of the segment from the base to L d: a strip with rounded ends that reaches L + r from
    the base. For a ground point p, s = clip(p . d, 0, L) is the nearest point of the
    segment (projection onto d, held inside the segment), and dist = |p - s d|.
    Penumbra: the sun is a disc about 0.5 degrees wide, not a point, so the shadow edge is
    a soft ramp, wider farther from the stick: width = 0.5 + 0.012 s cm. The occlusion
        occ = clip(0.5 - (dist - r) / width, 0, 1)
    is 1 inside, 0 outside, exactly 0.5 at distance r, and linear across the ramp.
    The ground brightness is multiplied by 1 - dark * occ.
    """
    doy = astro.day_of_year(cfg["date"])
    L, (de, dn) = astro.shadow_of_stick(cfg["stick_height_cm"], cfg["true_lat"], cfg["true_lon"],
                                         doy, clock, cfg["utc_offset"])
    cpp = cfg["cm_per_px"]
    bx, by = np.array(cfg["base_px"]) + rng.uniform(-1, 1, 2) * prof["shake_px"]   # camera shake
    yy, xx = np.mgrid[0:H, 0:W]
    px = (xx - bx) * cpp                    # east, cm
    py = -(yy - by) * cpp                   # north, cm (image y points south)
    s = np.clip(px * de + py * dn, 0, L)    # position along the shadow
    dist = np.hypot(px - s * de, py - s * dn)   # distance to the segment from the base to L d
    width = 0.5 + 0.012 * s                 # penumbra widens with distance from the stick
    r = cfg["stick_radius_cm"]
    occ = np.clip(0.5 - (dist - r) / width, 0, 1)   # 1 = full shadow, 0 = full sun
    dark = rng.uniform(*prof["darkness"])   # thin clouds make the shadow paler
    img = ground_img * (1 - dark * occ)[..., None]
    img[np.hypot(px, py) < r] = [0.36, 0.26, 0.17]   # the stick seen from above
    img *= 1 + prof["light"] * rng.normal()          # exposure: one random brightness factor per photo
    img += rng.normal(0, prof["sensor_noise"], img.shape)   # sensor noise: independent per pixel
    return np.clip(img, 0, 1), L


def generate(name):
    """Write config.json and, for every schedule, the photos plus times.csv (the times as
    written down, with the profile's human error) and truth.csv (the exact lengths)."""
    prof = PROFILES[name]
    cfg = dict(BASE_CFG, date=prof["date"])
    out = os.path.join(HERE, "..", "data", name)
    rng = np.random.default_rng(prof["seed"])
    g = ground(rng, prof)                    # one ground for all photos: the camera does not move
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "config.json"), "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=2)
    for bname, times in schedules().items():
        folder = os.path.join(out, bname)
        os.makedirs(folder, exist_ok=True)
        rows_t, rows_l = [], []
        for i, t in enumerate(times):
            # every photo gets its own fixed seed, so the data are reproducible
            r = np.random.default_rng(prof["seed"] + 1000 + i + 100 * len(bname))
            img, L = render(t, g, r, cfg, prof)
            fn = f"{bname}_{i:02d}.jpg"
            Image.fromarray((img * 255).astype(np.uint8)).save(os.path.join(folder, fn), quality=90)
            recorded = t + r.uniform(-1, 1) * prof["time_error_s"] / 3600   # what the photographer wrote down
            sec = int(round(recorded * 3600))
            rows_t.append((fn, f"{sec // 3600:02d}:{sec % 3600 // 60:02d}:{sec % 60:02d}"))
            rows_l.append((fn, f"{L:.4f}"))
        for fname, header, rows in (("times.csv", ("filename", "time"), rows_t),
                                    ("truth.csv", ("filename", "length_cm"), rows_l)):
            with open(os.path.join(folder, fname), "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(header)
                w.writerows(rows)
        print(f"{name}/{bname}: {len(times)} photos")


def main(names=None):
    for n in names or list(PROFILES):
        generate(n)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
