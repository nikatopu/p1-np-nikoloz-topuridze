"""Error and sensitivity analysis (run after main.py; it reuses the measured lengths).

E1  noise in the data: random photo-time errors and shadow-length errors (Monte Carlo)
E2  wrong stick height
E3  number of photos: equispaced vs Chebyshev times, spline vs polynomial (Runge)
E4  image quality: sensor noise, blur and the number of k-means clusters
E5  floating point: float32 vs float64, and the Vandermonde matrix vs barycentric form
E6  numerical differentiation: step size h of the central difference
E7  least-squares fit: polynomial degree vs robustness to noise (bias vs variance)

Usage: python code/sensitivity.py --data data/synthetic
"""
import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import dataio
from interp import NaturalSpline, Barycentric, central_diff, find_min
from main import METHODS, ROOT, estimate, measure_batch

SEED = 7


def load_lengths(out_dir, batch):
    """Times and lengths measured by main.py (lengths_<batch>.csv), so the photos are not
    processed again; plus the true lengths when the file has them."""
    with open(os.path.join(out_dir, f"lengths_{batch}.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    t = np.array([dataio.clock_to_hours(r["time"]) for r in rows])
    L = np.array([float(r["length_cm"]) for r in rows])
    truth = np.array([float(r["true_length_cm"]) for r in rows]) if "true_length_cm" in rows[0] else None
    return t, L, truth


def table(title, header, rows):
    """A markdown table with a heading."""
    out = [f"### {title}", "", "| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def e1_noise(cfg, data, md):
    """E1. Monte Carlo: add random errors to the measured data, estimate again, repeat
    300 times; report the mean |error| and the standard deviation of latitude and longitude.

    time errors:   t_j + U(-lv, lv) minutes (uniform),
    length errors: L_j + N(0, lv^2) cm (Gaussian).
    Why the longitude reacts strongly to length noise: noon t* solves f'(t*) = 0. A small
    change d f' of the derivative moves the root by d t* ~ -d f'(t*) / f''(t*) (first-order
    perturbation), and f'' is small because the curve is flat at its bottom. Every hour of
    d t* is 15 degrees of longitude.
    """
    rng = np.random.default_rng(SEED)
    trials = 300
    rows = []
    jitters = [0.5, 1.0, 2.0]          # minutes
    noises = [0.2, 0.5, 1.0]           # cm
    curves = {}
    for b, (t, L) in data.items():
        for mth in METHODS:
            stds = []
            for kind, levels in (("time", jitters), ("length", noises)):
                for lv in levels:
                    lat, lon = [], []
                    for _ in range(trials):
                        tt = t + (rng.uniform(-lv, lv, len(t)) / 60 if kind == "time" else 0)   # minutes -> hours
                        LL = L + (rng.normal(0, lv, len(L)) if kind == "length" else 0)
                        o = np.argsort(tt)     # jittered times can swap order; the curves need sorted nodes
                        e = estimate(tt[o], LL[o], cfg, mth)
                        lat.append(e["lat"] - cfg["true_lat"])
                        lon.append(e["lon"] - cfg["true_lon"])
                    lat, lon = np.array(lat), np.array(lon)
                    rows.append([b, mth, kind, f"±{lv} min" if kind == "time" else f"σ={lv} cm",
                                 f"{np.mean(np.abs(lat)):.4f}", f"{np.std(lat):.4f}",
                                 f"{np.mean(np.abs(lon)):.3f}", f"{np.std(lon):.3f}"])
                    if kind == "length":
                        stds.append(np.std(lon))
            curves[(b, mth)] = stds
    md.append(table("E1. Random errors in the data (300 Monte Carlo trials each)",
                    ["batch", "method", "perturbed", "level", "mean abs lat err (°)", "std lat (°)",
                     "mean abs lon err (°)", "std lon (°)"], rows))
    fig, ax = plt.subplots(figsize=(6, 4))
    for (b, mth), s in curves.items():
        ax.plot(noises, s, "o-", label=f"{b}, {mth}")
    ax.set_xlabel("shadow-length noise σ (cm)"); ax.set_ylabel("std of longitude estimate (°)")
    ax.set_title("E1: longitude is sensitive to length noise"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(md.out, "fig_e1_noise.png"), dpi=110); plt.close(fig)


def e2_height(cfg, data, md):
    """E2. Latitude computed with a stick height that is off by dH (same data).

    Expected: d phi ~ -L / (H^2 + L^2) * dH radians (astro.latitude_from_noon), about
    -0.47 degrees per cm for the synthetic data. The longitude does not use H at all, so it is not affected.
    """
    dH = [-2, -1, -0.5, 0, 0.5, 1, 2]
    rows = []
    for b, (t, L) in data.items():
        for d in dH:
            e = estimate(t, L, cfg, "spline", height=cfg["stick_height_cm"] + d)
            rows.append([b, f"{d:+}", f"{e['lat']:.3f}", f"{e['lat'] - cfg['true_lat']:+.3f}"])
    md.append(table("E2. Error in the measured stick height (spline)",
                    ["batch", "height error (cm)", "latitude", "latitude error (°)"], rows))


def nearest_unique(t_dense, targets):
    """Index of the dense photo closest to each target time, duplicates removed
    (so a subset can end up with fewer photos than targets)."""
    return np.unique([int(np.argmin(np.abs(t_dense - x))) for x in targets])


def e3_count(cfg, dense, md):
    """E3. Subsets of n photos taken from the dense set, at equispaced or Chebyshev times.

    For each subset and method: the max error of the curve against all dense points inside
    the subset's time range, and the latitude and longitude errors. As n grows, the
    single polynomial through equispaced nodes starts to oscillate near the ends (Runge);
    with Chebyshev nodes, and with the spline, it does not.
    """
    t, L = dense
    a, b = t.min(), t.max()
    ns = list(range(5, 16)) + [20, 25, 37]
    res = {}
    rows = []
    for kind in ("equispaced", "chebyshev"):
        for n in ns:
            if kind == "equispaced":
                # n indices spread evenly over the dense photos
                idx = np.unique(np.round(np.linspace(0, len(t) - 1, n)).astype(int))
            else:
                # the n Chebyshev times on [a, b], each replaced by the nearest dense photo
                j = np.arange(n)
                idx = nearest_unique(t, (a + b) / 2 + (b - a) / 2 * np.cos((2 * j + 1) * np.pi / (2 * n)))
            for mth in METHODS:
                e = estimate(t[idx], L[idx], cfg, mth)
                inside = (t >= t[idx].min()) & (t <= t[idx].max())
                err = np.max(np.abs(e["f"](t[inside]) - L[inside]))   # max error vs the dense data
                res.setdefault((kind, mth), []).append((len(idx), err, abs(e["lat"] - cfg["true_lat"]), abs(e["lon"] - cfg["true_lon"])))
                if n in (5, 10, 15, 25, 37):
                    rows.append([kind, mth, len(idx), f"{err:.3g}", f"{abs(e['lat'] - cfg['true_lat']):.3g}", f"{abs(e['lon'] - cfg['true_lon']):.3g}"])
    md.append(table("E3. Number of photos (subsets of the dense set)",
                    ["times", "method", "photos", "interp. max err (cm)", "abs lat err (°)", "abs lon err (°)"], rows))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for (kind, mth), v in res.items():
        v = np.array(v)
        st = "-" if mth == "spline" else "--"
        ax[0].semilogy(v[:, 0], v[:, 1], "o" + st, label=f"{kind}, {mth}")
        ax[1].semilogy(v[:, 0], np.maximum(v[:, 3], 1e-6), "o" + st, label=f"{kind}, {mth}")
    ax[0].set_title("E3: max interpolation error vs dense data"); ax[0].set_ylabel("cm")
    ax[1].set_title("E3: longitude error"); ax[1].set_ylabel("degrees")
    for x in ax:
        x.set_xlabel("number of photos"); x.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(md.out, "fig_e3_count.png"), dpi=110); plt.close(fig)


def e4_images(cfg, data_dir, base_lengths, md):
    """E4. The detector run again on the photos with extra Gaussian pixel noise, other
    numbers k of k-means clusters, and other blur widths. Lengths are compared with the
    truth (or with the baseline lengths when there is no truth); then lat and lon."""
    batch = "equispaced"
    cases = [("baseline", {}, None)]
    for s in (0.02, 0.05, 0.1):
        cases.append((f"noise σ={s}", {}, ("noise", s)))
    for k in (2, 4):
        cases.append((f"k = {k}", {"k": k}, None))
    for bs in (0.0, 2.5):
        cases.append((f"blur σ = {bs}", {"blur_sigma": bs}, None))
    rows = []
    for name, kw, pert in cases:
        perturb = None
        if pert is not None:
            rng = np.random.default_rng(SEED)
            # add N(0, s^2) noise to every pixel value, then clip back to [0, 1]
            # (default arguments fix s and r at their current values)
            perturb = lambda img, s=pert[1], r=rng: np.clip(img + r.normal(0, s, img.shape), 0, 1)
        m = measure_batch(data_dir, cfg, batch, perturb=perturb, **kw)
        ref = m["truth"] if m["truth"] is not None else base_lengths
        err = m["lengths"] - ref
        e = estimate(m["times"], m["lengths"], cfg, "spline")
        rows.append([name, f"{np.sqrt(np.mean(err ** 2)):.3f}", f"{np.max(np.abs(err)):.3f}",
                     f"{e['lat'] - cfg['true_lat']:+.4f}", f"{e['lon'] - cfg['true_lon']:+.3f}"])
        print("E4", name, rows[-1][1:])
    md.append(table(f"E4. Image quality and detector settings ({batch} batch, spline)",
                    ["case", "length RMS err (cm)", "length max err (cm)", "lat err (°)", "lon err (°)"], rows))


def e5_float(cfg, data, dense, md):
    """E5. Floating point.

    E5a: the whole estimate in float32 (machine epsilon 1.2e-7, about 7 digits) against
    float64 (2.2e-16, about 16 digits). Near 12 h, float32 numbers are 2^-20 h (3.4 ms)
    apart, so times themselves are already rounded.
    E5b: the same interpolating polynomial computed two ways. Monomial form: solve the
    square Vandermonde system V c = y, V[j, k] = x_j^k, then evaluate sum_k c_k t^k.
    cond(V) grows exponentially with the number of nodes; in raw hours (11.5..14.5) the
    columns 1, t, t^2, ... are nearly parallel, so it is huge even for few nodes.
    The relative error of c can reach about cond(V) * eps, so once cond(V) ~ 1/eps the
    coefficients are mostly round-off. The barycentric form computes the same polynomial
    stably and serves as the reference.
    """
    rows = []
    for b, (t, L) in data.items():
        for mth in METHODS:
            e64 = estimate(t, L, cfg, mth, np.float64)
            e32 = estimate(t, L, cfg, mth, np.float32)
            rows.append([b, mth, f"{abs(e64['noon'] - e32['noon']) * 3600:.3f}",
                         f"{abs(e64['lat'] - e32['lat']):.2e}", f"{abs(e64['lon'] - e32['lon']):.2e}"])
    md.append(table("E5a. float32 vs float64 (same data)",
                    ["batch", "method", "noon difference (s)", "lat difference (°)", "lon difference (°)"], rows))
    # Vandermonde vs barycentric: same polynomial, different computation
    t, L = dense
    g = NaturalSpline(t, L)                              # a smooth stand-in for the true curve
    tt = np.linspace(t.min(), t.max(), 500)
    ns = list(range(4, 31, 2))
    out = {"raw hours": [], "scaled [-1,1]": []}
    diffs = {"raw hours": [], "scaled [-1,1]": []}
    for n in ns:
        x = np.linspace(t.min(), t.max(), n)            # n equispaced nodes
        y = g(x)
        ref = Barycentric(x, y)(tt)                     # stable reference values
        for name in out:
            xs = x if name == "raw hours" else (2 * x - x.min() - x.max()) / (x.max() - x.min())
            ts = tt if name == "raw hours" else (2 * tt - x.min() - x.max()) / (x.max() - x.min())
            V = np.vander(xs, increasing=True)          # n x n, V[j, k] = xs_j^k
            out[name].append(np.linalg.cond(V))         # 2-norm condition number
            c = np.linalg.solve(V, y)
            # polyval wants the highest power first, hence c[::-1]
            diffs[name].append(np.max(np.abs(np.polyval(c[::-1], ts) - ref)))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for name in out:
        ax[0].semilogy(ns, out[name], "o-", label=name)
        ax[1].semilogy(ns, np.maximum(diffs[name], 1e-17), "o-", label=name)
    ax[0].axhline(1 / np.finfo(float).eps, color="r", ls=":", label="1/ε")
    ax[0].set_title("E5b: cond(V), Vandermonde matrix"); ax[0].set_xlabel("nodes")
    ax[1].set_title("E5b: |Vandermonde − barycentric| (cm)"); ax[1].set_xlabel("nodes")
    for x in ax:
        x.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(md.out, "fig_e5_vandermonde.png"), dpi=110); plt.close(fig)
    md.append(table("E5b. Vandermonde system (equispaced nodes in time)",
                    ["nodes", "cond(V), raw hours", "cond(V), scaled", "max diff to barycentric, raw (cm)", "scaled (cm)"],
                    [[n, f"{out['raw hours'][i]:.2e}", f"{out['scaled [-1,1]'][i]:.2e}",
                      f"{diffs['raw hours'][i]:.2e}", f"{diffs['scaled [-1,1]'][i]:.2e}"]
                     for i, n in enumerate(ns) if n in (4, 10, 16, 22, 30)]))


def e6_step(cfg, data, md):
    """E6. Central-difference step h, from 1e-1 to 1e-13 hours.

    Error of the central difference of the spline at 12:00 against its exact derivative.
    The spline is cubic on each piece, so its Taylor series stops at h^3 and, as long as
    12:00 +- h stays in one piece, the truncation error is exactly h^2 s''' / 6. Round-off
    adds about eps |s| / h. The log-log plot is therefore V-shaped: slope +2 for large h,
    slope -1 for small h. The table also shows how far solar noon moves when find_min uses
    the central difference instead of the exact derivative.
    """
    t, L = data["equispaced"]
    s = NaturalSpline(t, L)
    exact_noon = estimate(t, L, cfg, "spline")["noon"]
    t0 = 12.0
    hs = 10.0 ** -np.arange(1, 14)
    errs, noon_errs = [], []
    for h in hs:
        errs.append(abs(central_diff(s, t0, h) - s.deriv(t0)))
        # deriv builds f' from f; the default argument h=h fixes the current step
        e = estimate(t, L, cfg, "spline", deriv=lambda f, h=h: (lambda x: central_diff(f, x, h)))
        noon_errs.append(abs(e["noon"] - exact_noon) * 3600)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.loglog(hs, np.maximum(np.ravel(errs), 1e-18), "o-")
    ax.set_xlabel("step h (hours)"); ax.set_ylabel("|central difference − exact| (cm/h)")
    ax.set_title("E6: truncation vs round-off error")
    fig.tight_layout(); fig.savefig(os.path.join(md.out, "fig_e6_step.png"), dpi=110); plt.close(fig)
    md.append(table("E6. Central-difference step size (spline, equispaced batch)",
                    ["h (hours)", "derivative error at 12:00 (cm/h)", "noon error (s)"],
                    [[f"1e-{i + 1}", f"{float(np.ravel(errs[i])[0]):.2e}", f"{noon_errs[i]:.3g}"] for i in range(len(hs))]))


def e7_degree(cfg, data, md):
    """E7. Least-squares degree d: bias against variance.

    For each degree: the error without noise (bias: a low degree cannot follow the curve)
    and the spread over 200 trials with N(0, sigma^2) noise added to the lengths (variance).
    For a least-squares fit with p = d + 1 coefficients to m points, the fitted values have
    covariance sigma^2 P, where P = V (V^T V)^-1 V^T is the projection ("hat") matrix with
    trace(P) = p; so on average Var(fitted value) = sigma^2 p / m, and every extra degree
    lets more noise through. The interpolants pass exactly through the noisy points.
    RMS error = sqrt(mean(err^2)) = sqrt(mean(err)^2 + std(err)^2) combines both.
    """
    rng = np.random.default_rng(SEED)
    trials, sigma = 200, 0.5
    degs = list(range(2, 9))
    rows, curves = [], {}
    for b, (t, L) in data.items():
        for mth, d in [("lsq", d) for d in degs] + [("spline", None), ("barycentric", None)]:
            lat, lon = [], []
            for _ in range(trials):
                LL = L + rng.normal(0, sigma, len(L))
                e = estimate(t, LL, cfg, mth, deg=d or 4)
                lat.append(e["lat"] - cfg["true_lat"])
                lon.append(e["lon"] - cfg["true_lon"])
            lat, lon = np.array(lat), np.array(lon)
            e0 = estimate(t, L, cfg, mth, deg=d or 4)   # the same data without added noise
            name = f"lsq, degree {d}" if d else mth
            rows.append([b, name, f"{e0['lat'] - cfg['true_lat']:+.4f}", f"{e0['lon'] - cfg['true_lon']:+.3f}",
                         f"{np.std(lat):.4f}", f"{np.std(lon):.3f}", f"{np.sqrt(np.mean(lon ** 2)):.3f}"])
            curves.setdefault(b, {})[name] = np.sqrt(np.mean(lon ** 2))
    md.append(table(f"E7. Least-squares degree: error without noise, and spread with length noise σ = {sigma} cm ({trials} trials)",
                    ["batch", "method", "lat err, no noise (°)", "lon err, no noise (°)", "std lat (°)", "std lon (°)", "RMS lon err (°)"], rows))
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for i, (b, c) in enumerate(curves.items()):
        ax.semilogy(degs, [c[f"lsq, degree {d}"] for d in degs], "o-", color=f"C{i}", label=f"{b}, least squares")
        ax.axhline(c["spline"], color=f"C{i}", ls="--", lw=1, label=f"{b}, spline")
    ax.set_xlabel("polynomial degree"); ax.set_ylabel("RMS longitude error (°)")
    ax.set_title(f"E7: least squares vs spline, noise σ = {sigma} cm"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(md.out, "fig_e7_degree.png"), dpi=110); plt.close(fig)


class Report(list):
    """The markdown sections of sensitivity.md, plus the output folder (md.out) for figures."""
    def __init__(self, out):
        super().__init__()
        self.out = out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default=os.path.join(ROOT, "data", "synthetic"))
    p.add_argument("--out", default=None)
    a = p.parse_args()
    out = a.out or os.path.join(ROOT, "results", os.path.basename(os.path.normpath(a.data)))
    cfg = dataio.load_config(a.data)
    ref = cfg.get("reference_batch")
    # data: the sparse batches (equispaced, chebyshev); dense: the reference batch (E3, E5b)
    data = {}
    for b in cfg["batches"]:
        if b != ref and os.path.exists(os.path.join(out, f"lengths_{b}.csv")):
            t, L, _ = load_lengths(out, b)
            data[b] = (t, L)
    dense = None
    if ref and os.path.exists(os.path.join(out, f"lengths_{ref}.csv")):
        t, L, _ = load_lengths(out, ref)
        dense = (t, L)
    md = Report(out)
    md.append(f"# Sensitivity analysis for `{os.path.basename(os.path.normpath(a.data))}`\n")
    e1_noise(cfg, data, md); print("E1 done")
    e2_height(cfg, data, md); print("E2 done")
    if dense is not None:
        e3_count(cfg, dense, md); print("E3 done")
    if "equispaced" in data:
        e4_images(cfg, a.data, data["equispaced"][1], md); print("E4 done")
    e5_float(cfg, data, dense if dense is not None else data["equispaced"], md); print("E5 done")
    if "equispaced" in data:
        e6_step(cfg, data, md); print("E6 done")
    e7_degree(cfg, data, md); print("E7 done")
    with open(os.path.join(out, "sensitivity.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md))


if __name__ == "__main__":
    main()
