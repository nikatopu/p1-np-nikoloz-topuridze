"""Shadow detection: k-means colour clustering, Sobel edge detection and
sub-pixel refinement of the shadow tip by bilinear interpolation.

Pillow is used only to open the files; every numerical step is numpy.
"""
from collections import deque

import numpy as np
from PIL import Image, ImageOps

WORK_SIZE = 1000          # images are processed at about this many pixels on the long side


# ---------- loading and basic filters ----------

def load_rgb(path):
    """Photo as a float array in [0, 1], rotated upright using its EXIF orientation."""
    img = ImageOps.exif_transpose(Image.open(path)).convert("RGB")
    return np.asarray(img, dtype=np.float64) / 255.0


def work_factor(shape):
    """Integer downsampling factor so the long side is about WORK_SIZE pixels."""
    return max(1, int(np.ceil(max(shape[:2]) / WORK_SIZE)))


def downsample(img, f):
    """Average f x f blocks (an anti-aliased shrink)."""
    if f == 1:
        return img
    h, w = img.shape[0] // f * f, img.shape[1] // f * f
    img = img[:h, :w]
    return img.reshape(h // f, f, w // f, f, -1).mean(axis=(1, 3)).squeeze()


def gaussian_kernel(sigma):
    r = max(1, int(np.ceil(3 * sigma)))
    x = np.arange(-r, r + 1)
    k = np.exp(-x ** 2 / (2 * sigma ** 2))
    return k / k.sum()


def conv1d(img, k, axis):
    """Correlate a 2-D array with a 1-D kernel along one axis (reflect padding)."""
    r = len(k) // 2
    pad = [(0, 0), (0, 0)]
    pad[axis] = (r, r)
    p = np.pad(img, pad, mode="reflect")
    out = np.zeros_like(img)
    n = img.shape[axis]
    for j, kj in enumerate(k):
        sl = [slice(None), slice(None)]
        sl[axis] = slice(j, j + n)
        out += kj * p[tuple(sl)]
    return out


def gaussian_blur(img, sigma):
    if sigma <= 0:
        return img
    k = gaussian_kernel(sigma)
    if img.ndim == 3:
        return np.stack([gaussian_blur(img[..., c], sigma) for c in range(img.shape[2])], axis=2)
    return conv1d(conv1d(img, k, 0), k, 1)


def sobel(gray):
    """Sobel gradients: smoothing [1, 2, 1] along one axis, difference [-1, 0, 1]
    along the other, normalised by 1/8 so a unit ramp gives a gradient of 1."""
    s = np.array([1.0, 2.0, 1.0])
    d = np.array([-1.0, 0.0, 1.0])
    gx = conv1d(conv1d(gray, s, 0), d, 1) / 8.0
    gy = conv1d(conv1d(gray, d, 0), s, 1) / 8.0
    return gx, gy, np.hypot(gx, gy)


# ---------- k-means ----------

def kmeans(X, k, seed=0, iters=60):
    """Lloyd's k-means with k-means++ initialisation (squared Euclidean norm)."""
    rng = np.random.default_rng(seed)
    centers = [X[rng.integers(len(X))]]
    for _ in range(1, k):
        d2 = np.min(((X[:, None, :] - np.array(centers)[None]) ** 2).sum(-1), axis=1)
        centers.append(X[rng.choice(len(X), p=d2 / d2.sum())])
    C = np.array(centers)
    for _ in range(iters):
        labels = np.argmin(((X[:, None, :] - C[None]) ** 2).sum(-1), axis=1)
        newC = np.array([X[labels == j].mean(0) if np.any(labels == j) else C[j] for j in range(k)])
        if np.allclose(newC, C, atol=1e-7):
            break
        C = newC
    return C


def assign(X, C):
    return np.argmin(((X[:, None, :] - C[None]) ** 2).sum(-1), axis=1)


# ---------- connected region and bilinear sampling ----------

def region_grow(mask, seeds):
    """Breadth-first search: all mask pixels 8-connected to the seed pixels."""
    h, w = mask.shape
    out = np.zeros_like(mask, dtype=bool)
    q = deque()
    for (y, x) in seeds:
        if mask[y, x] and not out[y, x]:
            out[y, x] = True
            q.append((y, x))
    while q:
        y, x = q.popleft()
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                yy, xx = y + dy, x + dx
                if 0 <= yy < h and 0 <= xx < w and mask[yy, xx] and not out[yy, xx]:
                    out[yy, xx] = True
                    q.append((yy, xx))
    return out


def bilinear(img, xs, ys):
    """Bilinear interpolation of a 2-D array at real-valued points (x right, y down)."""
    h, w = img.shape
    xs = np.clip(xs, 0, w - 1.000001)
    ys = np.clip(ys, 0, h - 1.000001)
    x0 = np.floor(xs).astype(int)
    y0 = np.floor(ys).astype(int)
    fx, fy = xs - x0, ys - y0
    return ((1 - fx) * (1 - fy) * img[y0, x0] + fx * (1 - fy) * img[y0, x0 + 1]
            + (1 - fx) * fy * img[y0 + 1, x0] + fx * fy * img[y0 + 1, x0 + 1])


# ---------- the whole detector ----------

def detect_shadow(rgb, base_xy, k=3, blur_sigma=1.0, seed=0, sample=20000, window=12.0):
    """Measure the shadow length (in pixels of the ORIGINAL image).

    1. Downsample, blur, cluster the pixel colours with k-means; the darkest
       cluster is the shadow.
    2. Keep the shadow region connected to the stick base (BFS).
    3. Coarse tip: the far end of that region; its direction is the shadow axis.
    4. Sobel gradient magnitude, sampled along the axis by bilinear interpolation;
       the tip is the peak of the edge strength, refined to sub-pixel accuracy by
       fitting a parabola through the three samples around the peak.
    """
    f = work_factor(rgb.shape)
    img = downsample(rgb, f)
    bx, by = base_xy[0] / f, base_xy[1] / f
    smooth = gaussian_blur(img, blur_sigma)
    gray = smooth.mean(axis=2)

    # 1. k-means on colours
    X = smooth.reshape(-1, 3)
    rng = np.random.default_rng(seed)
    C = kmeans(X[rng.choice(len(X), min(sample, len(X)), replace=False)], k, seed=seed)
    labels = assign(X, C).reshape(gray.shape)
    shadow_label = int(np.argmin(C.mean(axis=1)))
    mask = labels == shadow_label

    # 2. connected region at the base
    yy, xx = np.nonzero(mask)
    near = np.hypot(xx - bx, yy - by)
    r = 6.0
    while not np.any(near < r) and r < 60:
        r *= 1.5
    seeds = list(zip(yy[near < r], xx[near < r]))
    region = region_grow(mask, seeds)

    # 3. coarse tip and axis
    ry, rx = np.nonzero(region)
    dist = np.hypot(rx - bx, ry - by)
    far = dist >= np.percentile(dist, 99.5)
    tip0 = np.array([rx[far].mean(), ry[far].mean()])
    axis = tip0 - np.array([bx, by])
    L0 = np.linalg.norm(axis)
    u = axis / L0
    v = np.array([-u[1], u[0]])                  # perpendicular

    # 4. edge strength along the axis, sub-pixel peak
    _, _, mag = sobel(gray)
    step = 0.1
    s = np.arange(max(L0 - window, 1.0), L0 + window, step)
    prof = np.zeros_like(s)
    for o in np.linspace(-1.5, 1.5, 7):           # average a narrow band across the axis
        prof += bilinear(mag, bx + s * u[0] + o * v[0], by + s * u[1] + o * v[1])
    prof /= 7
    j = int(np.argmax(prof))
    if 0 < j < len(prof) - 1:
        a, b0, c = prof[j - 1], prof[j], prof[j + 1]
        den = a - 2 * b0 + c
        shift = 0.5 * (a - c) / den if den != 0 else 0.0
    else:
        shift = 0.0
    L = s[j] + shift * step

    return {
        "length_px": L * f,                       # back to original pixels
        "tip_xy": (np.array([bx, by]) + L * u) * f,
        "direction": u,
        "factor": f,
        "work": img, "labels": labels, "mask": region, "edges": mag,
        "profile_s": s, "profile": prof, "base_work": (bx, by), "L_work": L, "centers": C,
    }
