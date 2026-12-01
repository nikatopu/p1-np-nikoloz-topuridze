# Estimating Solar Noon, Latitude and Longitude of Tbilisi from a Stick's Shadow

**Nikoloz Topuridze**, Numerical Programming, Project 1 (Kutaisi International University, Fall 2026).
Submitted 01.12.2026.

- **Repository:** https://github.com/nikatopu/p1-np-nikoloz-topuridze (tag `submission-2026-12-01`
  marks exactly what was submitted)
- **Report:** `report/p1_np_topuridze_nikoloz_report.pdf` (7 pages)
- **Presentation:** `presentation/p1_np_topuridze_nikoloz_presentation.pdf` (8 slides)
- **Supplementary:** `supplementary/p1_np_topuridze_nikoloz_supplementary.pdf` (full tables, derivations,
  photo protocol, simulated data)

A vertical stick is photographed from above at known times around midday. From each photo
the shadow length is measured (k-means clustering + Sobel edge detection + bilinear
interpolation). The lengths are interpolated in time (natural cubic spline and barycentric
Lagrange polynomial) or approximated by a least-squares polynomial, solar noon is found
where the derivative is zero, and from the shortest shadow and the time of noon the latitude
and longitude are computed. Two photo schedules are compared: equispaced times and
Chebyshev times.

**Data status:** all results come from **simulated photos**, generated from the true sun position
over Tbilisi, because the sky stayed cloudy and no real photos could be taken. `data/synthetic/` is a
clean test set; `data/simulated_field/` imitates real conditions (see below). Because the true answer
is known, the errors can be measured exactly. `data/real/` is empty (only a template `config.json`);
real photos go there and run through the same code unchanged.

## Course requirements covered

| Requirement | Where |
|---|---|
| Clustering | k-means (k-means++ start) on pixel colours separates shadow from ground: `imageproc.kmeans` |
| Edge detection | Sobel gradient magnitude, peak along the shadow axis = shadow tip: `imageproc.sobel`, `detect_shadow` |
| Interpolation | natural cubic spline (Thomas algorithm), barycentric Lagrange, bilinear (sub-pixel): `interp.py`, `imageproc.bilinear` |
| Approximation of data | least-squares polynomial fit, solved by QR: `interp.LeastSquaresPoly` |
| Numerical differentiation | central differences, spline derivative, step-size study (E6): `interp.central_diff` |
| Norms | k-means distances; max (L∞) and RMS (L2) errors of interpolants and measurements |
| Floating point and stability | float32 vs float64, Vandermonde conditioning vs barycentric form (E5) |
| Error and sensitivity analysis | `sensitivity.py`, experiments E1–E7 (see below) |

## Environment

Python 3.10 or newer, with:

```
pip install numpy pillow matplotlib
```

All numerical methods are written in numpy. Pillow only opens the photos and reads their
time stamps; matplotlib only draws the figures. Tested with Python 3.14.6, numpy 2.5.5, Pillow 13.0.0
and matplotlib 3.11.2 on macOS (Apple M2 Pro, 16 GB RAM).

The PDFs were built with TeX Live 2026 (pdflatex, beamer) by running `latexmk -pdf <file>.tex` inside
`report/`, `presentation/` and `supplementary/`; they include the figures from `results/`.

## Folder structure

```
README_topuridze_nikoloz.md
code/
  run_all.py         run everything
  make_synthetic.py  generate simulated photos with a known answer (two profiles)
  main.py            photos -> shadow lengths -> solar noon -> latitude, longitude
  sensitivity.py     error and sensitivity analysis (E1–E7)
  model_check.py     inverse formulas on the exact (noise-free) shadow curve: model-only error
  imageproc.py       k-means, Sobel, region growing, bilinear interpolation, shadow detector
  interp.py          Thomas algorithm, natural spline, barycentric Lagrange, least squares (QR), central differences
  astro.py           sun position, declination, equation of time, inverse formulas
  dataio.py          config, photo lists, photo times (times.csv or EXIF)
  calibrate.py       one-time scale and stick-position calibration for real photos
data/
  synthetic/         clean simulated photos (config.json, three batches)
  simulated_field/   realistic simulated photos standing in for real ones
  real/              your photos: config.json + equispaced/, chebyshev/, dense/
results/
  synthetic/, simulated_field/, real/   tables, figures and summaries
report/          p1_np_topuridze_nikoloz_report.tex / .pdf
presentation/    p1_np_topuridze_nikoloz_presentation.tex / .pdf
supplementary/   p1_np_topuridze_nikoloz_supplementary.tex / .pdf
```

## How to run

Simulated data (each command generates its photos first):

```
python code/run_all.py                               # clean synthetic set
python code/run_all.py --data data/simulated_field   # realistic simulated set
```

Real photos (after calibration, see below):

```
python code/run_all.py --data data/real
```

`main.py` and `sensitivity.py` can also be run separately with the same `--data` argument.

**Run time (measured):** 145 s in total for both commands above (69 s for `synthetic`, 76 s for
`simulated_field`; 57 photos of 1600×1200 each) on an Apple M2 Pro laptop. The very first run took
168 s because matplotlib builds its font cache once. Well under the 10-minute limit.

**Determinism:** all random numbers use fixed seeds. Three consecutive runs gave byte-identical
`estimates.csv`, `lengths_*.csv`, `summary.md` and `sensitivity.md`. On another computer, only the
round-off-dominated cells of experiment E5 (float32 differences, condition numbers above 1/ε, errors of
ill-conditioned Vandermonde solves) may differ, because they depend on the linear-algebra library.

## Expected outputs (in `results/<data name>/`)

| File | Content |
|---|---|
| `summary.md`, `estimates.csv` | solar noon, shortest shadow, latitude and longitude with errors, per batch and method |
| `lengths_<batch>.csv` | measured shadow length of every photo (and the true length for synthetic data) |
| `fig_detection.png` | photo, k-means labels, Sobel edges, detected shadow and tip, edge profile |
| `fig_curves.png` | shadow length over time and its derivative, spline vs polynomial, both schedules |
| `sensitivity.md` | tables for experiments E1–E7 |
| `model_check.md` | inverse formulas on the exact shadow curve: latitude recovered to ~1e-5°, model-only longitude bias (~0.03–0.04°) |
| `fig_e1_noise.png`, `fig_e3_count.png`, `fig_e5_vandermonde.png`, `fig_e6_step.png`, `fig_e7_degree.png` | sensitivity figures |

Sensitivity experiments:

- **E1** random errors in the photo times and in the shadow lengths (Monte Carlo, 300 trials)
- **E2** error in the measured stick height
- **E3** number of photos, equispaced vs Chebyshev, spline vs polynomial (Runge phenomenon)
- **E4** image noise, blur and the number of k-means clusters
- **E5** float32 vs float64; Vandermonde matrix conditioning vs the barycentric form
- **E6** step size of the central difference (truncation vs round-off error)
- **E7** least-squares degree (2 to 8) under shadow-length noise: bias vs variance, compared with the spline and the polynomial

## The two simulated data sets

Both follow the true sun position over Tbilisi, so the correct answer is known exactly.

| | `synthetic` | `simulated_field` |
|---|---|---|
| Purpose | check that the method is correct | stand-in for real photos |
| Date | 2026-11-25 | 2026-12-01 |
| Sensor noise (σ, on a 0–1 scale) | 0.012 | 0.03 |
| Ground | light texture, 4 stains | rougher texture, 8 stains |
| Shadow darkness | constant | varies (thin clouds) |
| Camera shake | none | up to ±2 px |
| Recorded photo times | exact | up to ±30 s human error |

## Taking the real photos

1. **Stick:** straight, about 50 cm tall and 2–4 cm thick (a broom handle works). Stand it
   exactly vertical on flat, plain, light ground. Measure its height above the ground and its
   radius.
2. **Phone:** fixed above the stick, pointing straight down, never moved during the session.
   The whole shadow must stay in the frame: in late November it is about 1.9 to 2.3 times the
   stick's height and swings from north-west to north-east.
3. **Ruler:** lay a ruler or tape measure flat on the ground in the frame, for the scale.
4. **Times:** from 11:30 to 14:30 (solar noon in Tbilisi is about 12:47 in late November).
   Easiest: one photo every 5 minutes (the `dense` set); the two batches are then subsets.
   Schedules with 10 photos:
   - equispaced: 11:30, 11:50, 12:10, 12:30, 12:50, 13:10, 13:30, 13:50, 14:10, 14:30
   - Chebyshev:  11:31, 11:40, 11:56, 12:19, 12:46, 13:14, 13:41, 14:04, 14:20, 14:29
5. Put the photos in `data/real/equispaced/`, `data/real/chebyshev/` (and `data/real/dense/`).
   Times are read from the photos' EXIF; if they are missing, add a `times.csv` to the folder
   with the columns `filename,time` (for example `IMG_0001.jpg,12:46:10`).

## Calibration (once, real photos only)

```
python code/calibrate.py data/real/equispaced/<any photo>.jpg
```

Click the stick's centre, then two marks on the ruler, and type the distance between them in cm.
This writes `base_px` and `cm_per_px` into `data/real/config.json`. Then set in that file:

| Field | Meaning |
|---|---|
| `stick_height_cm`, `stick_radius_cm` | your measurements |
| `date` | the day the photos were taken, `YYYY-MM-DD` |
| `utc_offset` | 4 for Georgia |
| `true_lat`, `true_lon` | reference position of the place (41.7167, 44.7833 for central Tbilisi; use your exact spot if you know it) |
| `batches`, `reference_batch` | folder names; the reference batch (dense) is used to measure interpolation error |

## Notes

- A thick stick's shadow reaches one stick radius past the shadow of its centre line, so the
  radius is subtracted from every measured length.
- The shadow-length curve is flat at noon, so the time of noon (and the longitude) is much more
  sensitive to measurement noise than the shortest length (and the latitude). See E1.
- High-degree polynomials through many equispaced photos oscillate (Runge phenomenon). The
  summary flags results where this makes the polynomial's minimum meaningless.
- Interpolation passes through every noisy point, so its derivative wobbles; the least-squares
  fit averages the noise out and gives a far more reliable time of noon (E7). The default
  degree is 4 (`LSQ_DEGREE` in `main.py`): degree 2 scatters least but slightly biases the
  latitude.
