"""Main pipeline: photos -> shadow lengths -> solar noon -> latitude and longitude.

Usage:
    python code/main.py --data data/synthetic
    python code/main.py --data data/real
Results go to results/<name of the data folder>/.

Steps, for every batch of photos (equispaced, chebyshev, dense):
  1. imageproc.detect_shadow measures each shadow in pixels; times cm_per_px gives cm.
  2. Each of the three methods (spline, barycentric, least squares) turns the
     points (t_j, L_j) into a curve L(t).
  3. interp.find_min finds the time t* of the shortest shadow (solar noon) and L_min.
  4. astro gives latitude from L_min and longitude from t*.
"""
import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import astro
import dataio
import imageproc as ip
from interp import Barycentric, LeastSquaresPoly, NaturalSpline, find_min

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
METHODS = ("spline", "barycentric", "lsq")
LSQ_DEGREE = 4


def fmt_clock(h):
    """Hours -> 'HH:MM:SS', rounded to the nearest second."""
    s = int(round(h * 3600))
    return f"{s // 3600:02d}:{s % 3600 // 60:02d}:{s % 60:02d}"


# ---------- measuring ----------

def measure_batch(data_dir, cfg, batch, keep=False, perturb=None, **detect_kw):
    """Shadow length (cm) of every photo in one batch.

    perturb: optional function rgb -> rgb applied before detection (sensitivity tests).
    """
    folder = os.path.join(data_dir, batch)
    names, times = dataio.photo_times(folder)
    truth = dataio.load_truth(folder)
    lengths, details = [], []
    for n in names:
        rgb = ip.load_rgb(os.path.join(folder, n))
        if perturb is not None:
            rgb = perturb(rgb)
        r = ip.detect_shadow(rgb, cfg["base_px"], **detect_kw)
        # pixels -> cm with one scale factor: the camera looks straight down at flat ground.
        # A thick stick's shadow reaches one radius past its centre line
        lengths.append(r["length_px"] * cfg["cm_per_px"] - cfg.get("stick_radius_cm", 0.0))
        if keep:
            details.append(r)
    # sort by time: the interpolants need increasing nodes
    order = np.argsort(times)
    out = {
        "names": [names[i] for i in order],
        "times": np.array(times)[order],
        "lengths": np.array(lengths)[order],
        "truth": None if truth is None else np.array([truth[names[i]] for i in order]),
    }
    if keep:
        out["details"] = [details[i] for i in order]
    return out


# ---------- estimating ----------

def interpolant(method, t, L, dtype=np.float64, deg=LSQ_DEGREE):
    """The curve L(t) for one method. All three have the same interface: f(t), f.deriv(t)."""
    if method == "spline":
        return NaturalSpline(t, L, dtype)
    if method == "barycentric":
        return Barycentric(t, L, dtype)
    return LeastSquaresPoly(t, L, deg, dtype)


def estimate(t, L, cfg, method, dtype=np.float64, height=None, deriv=None, deg=LSQ_DEGREE):
    """Solar noon, shortest shadow, latitude and longitude from (time, length) data.

    1. f = curve through (or least-squares fit to) the points (t_j, L_j).
    2. Solar noon t* = the minimum of f on [t_min, t_max], found by find_min as the zero
       of f'. f' is the curve's own derivative unless `deriv` builds another one (experiment
       E6 passes a central difference).
    3. L_min = f(t*). Latitude from L_min and the stick height, longitude from t*.
    `height` replaces the stick height (experiment E2); `dtype` sets the floating-point
    precision (experiment E5); `deg` is the least-squares degree (experiment E7).
    """
    f = interpolant(method, t, L, dtype, deg)
    df = deriv(f) if deriv is not None else f.deriv
    noon, Lmin, interior = find_min(f, df, float(t.min()), float(t.max()))
    doy = astro.day_of_year(cfg["date"])
    H = cfg["stick_height_cm"] if height is None else height
    lat = astro.latitude_from_noon(H, Lmin, doy, noon, cfg["utc_offset"])
    lon = astro.longitude_from_noon(noon, doy, cfg["utc_offset"])
    return {"noon": noon, "Lmin": Lmin, "lat": float(lat), "lon": float(lon),
            "interior": interior, "f": f}


def true_curve(cfg, t):
    """Exact shadow length at times t from the sun model, at the true position (for plots)."""
    doy = astro.day_of_year(cfg["date"])
    return astro.shadow_of_stick(cfg["stick_height_cm"], cfg["true_lat"], cfg["true_lon"],
                                 doy, t, cfg["utc_offset"])[0]


# ---------- outputs ----------

def save_lengths(out_dir, batch, m):
    """Write lengths_<batch>.csv: time and measured length of every photo, and the error
    against the true length when it is known (synthetic data)."""
    with open(os.path.join(out_dir, f"lengths_{batch}.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["filename", "time", "length_cm"] + (["true_length_cm", "error_cm"] if m["truth"] is not None else []))
        for i, n in enumerate(m["names"]):
            row = [n, fmt_clock(m["times"][i]), f"{m['lengths'][i]:.4f}"]
            if m["truth"] is not None:
                row += [f"{m['truth'][i]:.4f}", f"{m['lengths'][i] - m['truth'][i]:+.4f}"]
            w.writerow(row)


def plot_detection(out_dir, m, cfg):
    """fig_detection.png: the detector's steps on the middle photo of the batch."""
    r = m["details"][len(m["details"]) // 2]
    bx, by = r["base_work"]
    u = r["direction"]
    tip = np.array([bx, by]) + r["L_work"] * u
    fig, ax = plt.subplots(1, 5, figsize=(20, 4))
    ax[0].imshow(r["work"]); ax[0].set_title("photo")
    ax[1].imshow(r["labels"], cmap="viridis"); ax[1].set_title(f"k-means, k={len(r['centers'])}")
    ax[2].imshow(r["edges"], cmap="magma"); ax[2].set_title("Sobel |grad|")
    ax[3].imshow(r["work"]); ax[3].imshow(np.ma.masked_where(~r["mask"], r["mask"]), cmap="autumn", alpha=0.6)
    ax[3].plot([bx, tip[0]], [by, tip[1]], "c-", lw=1); ax[3].plot(*tip, "c+", ms=14, mew=2)
    ax[3].set_title("shadow region + tip")
    for a in ax[:4]:
        a.axis("off")
    ax[4].plot(r["profile_s"], r["profile"]); ax[4].axvline(r["L_work"], color="r")
    ax[4].set_xlabel("distance from base (work px)"); ax[4].set_title("edge strength along axis")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig_detection.png"), dpi=110)
    plt.close(fig)


def plot_curves(out_dir, meas, ests, cfg, batches, ref):
    """fig_curves.png: for each batch, the three curves with their minima (top row) and
    their derivatives, whose zero is solar noon (bottom row)."""
    fig, axes = plt.subplots(2, len(batches), figsize=(7 * len(batches), 8), squeeze=False)
    tt = np.linspace(min(meas[b]["times"].min() for b in batches), max(meas[b]["times"].max() for b in batches), 600)
    for j, b in enumerate(batches):
        a, d = axes[0, j], axes[1, j]
        if ref and ref in meas:
            a.plot(meas[ref]["times"], meas[ref]["lengths"], ".", color="0.7", label="dense reference")
        if "true_lat" in cfg and meas[b]["truth"] is not None:
            a.plot(tt, true_curve(cfg, tt), "k:", lw=1, label="true")
        for mth, col in zip(METHODS, ("C0", "C1", "C2")):
            e = ests[(b, mth)]
            a.plot(tt, e["f"](tt), color=col, label=f"least squares, degree {LSQ_DEGREE}" if mth == "lsq" else mth)
            a.axvline(e["noon"], color=col, ls="--", lw=0.8)
            d.plot(tt, e["f"].deriv(tt), color=col, label=mth)
        a.plot(meas[b]["times"], meas[b]["lengths"], "ko", ms=5, label="photos")
        a.set_title(f"{b}: shadow length"); a.set_ylabel("cm"); a.legend(fontsize=8)
        d.axhline(0, color="k", lw=0.6); d.set_title(f"{b}: derivative (zero = solar noon)")
        d.set_xlabel("local time (h)"); d.set_ylabel("cm / h"); d.legend(fontsize=8)
        d.set_ylim(-40, 40)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig_curves.png"), dpi=110)
    plt.close(fig)


def interp_errors(meas, ests, b, mth, ref):
    """Max and RMS (discrete L-infinity and L2) error of an interpolant against the dense set.

    e_j = f(t_j) - L_j at the dense photos t_j that lie inside the batch's time range
    (points outside would measure extrapolation). max = max_j |e_j|,
    RMS = sqrt(mean_j e_j^2). The dense lengths are measurements too, so the error
    includes their measurement noise.
    """
    if not ref or ref not in meas or b == ref:
        return None, None
    tr, Lr = meas[ref]["times"], meas[ref]["lengths"]
    inside = (tr >= meas[b]["times"].min()) & (tr <= meas[b]["times"].max())
    e = ests[(b, mth)]["f"](tr[inside]) - Lr[inside]
    return float(np.max(np.abs(e))), float(np.sqrt(np.mean(e ** 2)))


def run(data_dir, out_dir):
    """The whole pipeline on one data folder; writes CSVs, figures and summary.md."""
    cfg = dataio.load_config(data_dir)
    os.makedirs(out_dir, exist_ok=True)
    # batches whose folder exists and has photos (data/real may have empty folders)
    batches = [b for b in cfg["batches"] if os.path.isdir(os.path.join(data_dir, b))
               and dataio.list_images(os.path.join(data_dir, b))]
    if not batches:
        raise SystemExit(f"No photos found in the batch folders of {data_dir}")
    ref = cfg.get("reference_batch")          # the dense batch: a reference curve for the others
    meas, ests = {}, {}
    # image processing; the detector's intermediate images are kept for the first batch only
    for b in batches:
        meas[b] = measure_batch(data_dir, cfg, b, keep=(b == batches[0]))
        save_lengths(out_dir, b, meas[b])
        print(f"measured {b}: {len(meas[b]['names'])} photos")
    plot_detection(out_dir, meas[batches[0]], cfg)
    # every batch with every method
    for b in batches:
        for mth in METHODS:
            ests[(b, mth)] = estimate(meas[b]["times"], meas[b]["lengths"], cfg, mth)

    # the dense batch appears as grey reference points, not as a panel of its own
    shown = [b for b in batches if b != ref] or batches
    plot_curves(out_dir, meas, ests, cfg, shown, ref)

    rows = []
    for b in batches:
        for mth in METHODS:
            e = ests[(b, mth)]
            emax, erms = interp_errors(meas, ests, b, mth, ref)
            rows.append({
                "batch": b, "method": mth, "photos": len(meas[b]["names"]),
                "noon": fmt_clock(e["noon"]), "Lmin_cm": e["Lmin"],
                "lat": e["lat"], "lat_err": e["lat"] - cfg["true_lat"],
                "lon": e["lon"], "lon_err": e["lon"] - cfg["true_lon"],
                "interp_max_cm": emax, "interp_rms_cm": erms, "interior_min": e["interior"],
            })
    with open(os.path.join(out_dir, "estimates.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # measurement error against the true lengths: max |err|, RMS, and the mean (a bias)
    det = []
    for b in batches:
        if meas[b]["truth"] is not None:
            err = meas[b]["lengths"] - meas[b]["truth"]
            det.append(f"| {b} | {np.max(np.abs(err)):.3f} | {np.sqrt(np.mean(err ** 2)):.3f} | {np.mean(err):+.3f} |")
    lines = [f"# Results for `{os.path.basename(os.path.normpath(data_dir))}`", "",
             f"Date {cfg['date']}, stick {cfg['stick_height_cm']} cm, reference latitude {cfg['true_lat']} N, "
             f"longitude {cfg['true_lon']} E.", "",
             "| batch | method | photos | solar noon | shortest shadow (cm) | latitude | error | longitude | error | max err vs dense (cm) | RMS err vs dense (cm) |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        fm = lambda v: "-" if v is None else f"{v:.3f}"
        lines.append(f"| {r['batch']} | {r['method']} | {r['photos']} | {r['noon']} | {r['Lmin_cm']:.3f} | "
                     f"{r['lat']:.3f} | {r['lat_err']:+.3f} | {r['lon']:.3f} | {r['lon_err']:+.3f} | "
                     f"{fm(r['interp_max_cm'])} | {fm(r['interp_rms_cm'])} |")
    # A minimum more than 10 % below the shortest measured shadow means the curve overshoots
    # between the points: polynomial oscillation, not a real dip in the data.
    wild = [r for r in rows if r["Lmin_cm"] < 0.9 * min(meas[r["batch"]]["lengths"])]
    if wild:
        lines += ["", "Note: " + ", ".join(f"{r['batch']}/{r['method']}" for r in wild)
                  + ": the interpolant dips far below the data, so its minimum is meaningless "
                  "(high-degree polynomial oscillation, the Runge phenomenon)."]
    if det:
        lines += ["", "Shadow measurement error against the true lengths (synthetic data):", "",
                  "| batch | max (cm) | RMS (cm) | mean (cm) |", "|---|---|---|---|"] + det
    with open(os.path.join(out_dir, "summary.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return cfg, meas, ests


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default=os.path.join(ROOT, "data", "synthetic"))
    p.add_argument("--out", default=None)
    a = p.parse_args()
    out = a.out or os.path.join(ROOT, "results", os.path.basename(os.path.normpath(a.data)))
    run(a.data, out)


if __name__ == "__main__":
    main()
