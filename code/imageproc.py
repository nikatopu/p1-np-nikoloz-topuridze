"""Shadow detection: k-means colour clustering, Sobel edge detection and
sub-pixel refinement of the shadow tip by bilinear interpolation.

Pillow is used only to open the files; every numerical step is numpy.

Images are numpy arrays indexed [row, column] = [y, x]: x grows to the right, y grows
downwards. Colour images have a third axis (R, G, B) with values in [0, 1].
"""
from collections import deque

import numpy as np
from PIL import Image, ImageOps

WORK_SIZE = 1000          # images are processed at about this many pixels on the long side


# ---------- loading and basic filters ----------

def load_rgb(path):
    """Photo as a float array in [0, 1], rotated upright using its EXIF orientation.

    Phones save the sensor image unrotated plus a tag that says how to rotate it;
    exif_transpose applies it, so pixel coordinates match what one sees (and what was
    clicked in calibrate.py). 8-bit values 0..255 are divided by 255.
    """
    img = ImageOps.exif_transpose(Image.open(path)).convert("RGB")
    return np.asarray(img, dtype=np.float64) / 255.0


def work_factor(shape):
    """Integer downsampling factor so the long side is about WORK_SIZE pixels.

    f = ceil(long side / WORK_SIZE). A length measured on the reduced image is
    multiplied by f to get back to pixels of the original photo.
    """
    return max(1, int(np.ceil(max(shape[:2]) / WORK_SIZE)))


def downsample(img, f):
    """Average f x f blocks (an anti-aliased shrink).

    Each output pixel is the mean of an f x f block. Averaging is a low-pass (box) filter
    applied before keeping one value in f, so fine detail does not fold into false
    patterns (aliasing). Independent pixel noise also drops by a factor f, since the
    standard deviation of a mean of f^2 values is sigma / f.
    """
    if f == 1:
        return img
    h, w = img.shape[0] // f * f, img.shape[1] // f * f   # crop to a multiple of f
    img = img[:h, :w]
    # split each axis into (block number, position in the block) and average over the positions
    return img.reshape(h // f, f, w // f, f, -1).mean(axis=(1, 3)).squeeze()


def gaussian_kernel(sigma):
    """Sampled 1-D Gaussian G(x) = exp(-x^2 / (2 sigma^2)) for x = -r..r, r = ceil(3 sigma).

    +-3 sigma holds 99.7 % of the bell, so cutting it there loses almost nothing. The
    kernel is divided by its sum, so a flat region keeps its brightness after blurring.
    """
    r = max(1, int(np.ceil(3 * sigma)))
    x = np.arange(-r, r + 1)
    k = np.exp(-x ** 2 / (2 * sigma ** 2))
    return k / k.sum()


def conv1d(img, k, axis):
    """Correlate a 2-D array with a 1-D kernel along one axis (reflect padding).

    With len(k) = 2r + 1, along the chosen axis:
        out[i] = sum_{m=-r..r} k[m + r] * img[i + m].
    For a symmetric kernel (Gaussian, [1, 2, 1]) this is the same as convolution.
    For d = [-1, 0, 1] it gives img[i+1] - img[i-1], a central difference that is
    positive where the brightness grows with the index.
    The image is padded with r mirrored pixels on each side, so the output has the size
    of the input and the borders do not see a false step down to zero. The loop runs over
    the 2r + 1 kernel entries, not over pixels: each one adds a shifted copy of the whole
    image, weighted by k[j].
    """
    r = len(k) // 2
    pad = [(0, 0), (0, 0)]
    pad[axis] = (r, r)
    p = np.pad(img, pad, mode="reflect")
    out = np.zeros_like(img)
    n = img.shape[axis]
    for j, kj in enumerate(k):
        sl = [slice(None), slice(None)]
        sl[axis] = slice(j, j + n)             # p shifted by j: p[i + j] = img[i + j - r]
        out += kj * p[tuple(sl)]
    return out


def gaussian_blur(img, sigma):
    """Gaussian blur with standard deviation sigma (pixels).

    The 2-D Gaussian factorises, G(x, y) = G(x) G(y), so the 2-D convolution equals a 1-D
    blur along the columns followed by a 1-D blur along the rows: 2(2r+1) instead of
    (2r+1)^2 operations per pixel. Colour images are blurred one channel at a time.
    Blurring removes pixel noise before clustering and differentiation (differences
    amplify noise).
    """
    if sigma <= 0:
        return img
    k = gaussian_kernel(sigma)
    if img.ndim == 3:
        return np.stack([gaussian_blur(img[..., c], sigma) for c in range(img.shape[2])], axis=2)
    return conv1d(conv1d(img, k, 0), k, 1)


def sobel(gray):
    """Sobel gradients: smoothing [1, 2, 1] along one axis, difference [-1, 0, 1]
    along the other, normalised by 1/8 so a unit ramp gives a gradient of 1.

    The 3 x 3 Sobel kernel is the outer product of the two; for gx:
        [1, 2, 1]^T x [-1, 0, 1] = [[-1, 0, 1], [-2, 0, 2], [-1, 0, 1]],
    a central difference in x averaged over three rows with weights 1 : 2 : 1, which
    reduces noise. Normalisation: on the ramp I = x the difference gives 2 and the
    smoothing weights add up to 4, hence the 8.
    Returns gx (along x, the columns), gy (along y, the rows, downwards) and the gradient
    magnitude |grad I| = sqrt(gx^2 + gy^2), largest on edges such as the shadow border.
    """
    s = np.array([1.0, 2.0, 1.0])
    d = np.array([-1.0, 0.0, 1.0])
    gx = conv1d(conv1d(gray, s, 0), d, 1) / 8.0    # smooth along y, differentiate along x
    gy = conv1d(conv1d(gray, d, 0), s, 1) / 8.0    # differentiate along y, smooth along x
    return gx, gy, np.hypot(gx, gy)


# ---------- k-means ----------

def kmeans(X, k, seed=0, iters=60):
    """Lloyd's k-means with k-means++ initialisation (squared Euclidean norm).

    X has one point per row (here a pixel colour (R, G, B)). The method looks for k centres
    c_1..c_k that minimise the within-cluster sum of squares
        J = sum_i min_j ||x_i - c_j||^2.
    k-means++ start: the first centre is a random point; every next centre is drawn with
    probability proportional to D(x)^2, the squared distance from x to the nearest centre
    chosen so far. Far-away points are likely to be chosen, so the centres start spread out.
    Lloyd's iteration alternates two steps:
      assignment: every point goes to its nearest centre (the best labels for fixed centres);
      update:     every centre moves to the mean of its points (the mean is the point with
                  the smallest sum of squared distances to a set of points).
    Neither step can increase J and there are finitely many labelings, so the method
    converges, to a local minimum of J. It stops when the centres stop moving or after
    `iters` rounds.
    """
    rng = np.random.default_rng(seed)
    centers = [X[rng.integers(len(X))]]       # k-means++: the first centre uniformly at random
    for _ in range(1, k):
        # (N, 1, 3) - (1, j, 3) -> (N, j, 3) differences; squared and summed -> (N, j) squared
        # distances to the centres chosen so far; min -> D(x)^2 for every point
        d2 = np.min(((X[:, None, :] - np.array(centers)[None]) ** 2).sum(-1), axis=1)
        centers.append(X[rng.choice(len(X), p=d2 / d2.sum())])   # draw with probability ~ D(x)^2
    C = np.array(centers)
    for _ in range(iters):
        labels = np.argmin(((X[:, None, :] - C[None]) ** 2).sum(-1), axis=1)   # assignment step
        # update step: mean of every cluster (an empty cluster keeps its old centre)
        newC = np.array([X[labels == j].mean(0) if np.any(labels == j) else C[j] for j in range(k)])
        if np.allclose(newC, C, atol=1e-7):  # converged: the centres no longer move
            break
        C = newC
    return C


def assign(X, C):
    """Index of the nearest centre for every row of X (the assignment step alone).
    The centres are fitted on a random sample of pixels; this then labels all pixels."""
    return np.argmin(((X[:, None, :] - C[None]) ** 2).sum(-1), axis=1)


# ---------- connected region and bilinear sampling ----------

def region_grow(mask, seeds):
    """Breadth-first search: all mask pixels 8-connected to the seed pixels.

    Two pixels are 8-connected neighbours if they touch by a side or by a corner.
    Starting from the seeds, the queue repeatedly takes a pixel and adds its unvisited
    neighbours that are in the mask. The result is the union of the connected parts of the
    mask that contain a seed. Every pixel enters the queue at most once, so the cost is
    O(number of pixels). This keeps the shadow attached to the stick and drops other
    dark blobs (stains, darker ground).
    """
    h, w = mask.shape
    out = np.zeros_like(mask, dtype=bool)     # pixels already reached
    q = deque()
    for (y, x) in seeds:
        if mask[y, x] and not out[y, x]:
            out[y, x] = True
            q.append((y, x))
    while q:
        y, x = q.popleft()                    # first in, first out: breadth-first order
        for dy in (-1, 0, 1):                 # the 8 neighbours (and the pixel itself,
            for dx in (-1, 0, 1):             # which is already marked and so skipped)
                yy, xx = y + dy, x + dx
                if 0 <= yy < h and 0 <= xx < w and mask[yy, xx] and not out[yy, xx]:
                    out[yy, xx] = True
                    q.append((yy, xx))
    return out


def bilinear(img, xs, ys):
    """Bilinear interpolation of a 2-D array at real-valued points (x right, y down).

    The point (x, y) lies in the cell with corners (x0, y0), (x0+1, y0), (x0, y0+1),
    (x0+1, y0+1), where x0 = floor(x), y0 = floor(y). With fx = x - x0 and fy = y - y0 the
    value is the weighted mean of the four corners, with weights
        (1-fx)(1-fy),  fx(1-fy),  (1-fx)fy,  fx fy        (they add up to 1),
    i.e. linear interpolation along x on both rows, then along y between the two results.
    It is exact for every function a + bx + cy + dxy and continuous from cell to cell,
    so the edge strength can be sampled at sub-pixel positions in any direction.
    """
    h, w = img.shape
    # keep x0 + 1 <= w - 1 and y0 + 1 <= h - 1, so all four corners exist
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

    Steps 1-3 give the length to about a pixel; step 4 places the tip where the
    brightness changes fastest across the shadow's end, to a fraction of a pixel.
    """
    f = work_factor(rgb.shape)
    img = downsample(rgb, f)
    bx, by = base_xy[0] / f, base_xy[1] / f       # stick base in pixels of the reduced image
    smooth = gaussian_blur(img, blur_sigma)
    gray = smooth.mean(axis=2)                    # brightness = mean of R, G, B

    # 1. k-means on colours. Every pixel is a point in RGB space; shadowed ground is the
    #    same material with less light, so its colours form the darkest cluster.
    X = smooth.reshape(-1, 3)                     # one row (R, G, B) per pixel
    rng = np.random.default_rng(seed)
    # fit the centres on a random sample of pixels (speed), then label every pixel
    C = kmeans(X[rng.choice(len(X), min(sample, len(X)), replace=False)], k, seed=seed)
    labels = assign(X, C).reshape(gray.shape)
    shadow_label = int(np.argmin(C.mean(axis=1)))   # the centre with the lowest brightness
    mask = labels == shadow_label

    # 2. connected region at the base. Seeds: shadow pixels within r of the base; the
    #    search radius grows by 1.5x until some are found (up to about 60 px).
    yy, xx = np.nonzero(mask)
    near = np.hypot(xx - bx, yy - by)
    r = 6.0
    while not np.any(near < r) and r < 60:
        r *= 1.5
    seeds = list(zip(yy[near < r], xx[near < r]))
    region = region_grow(mask, seeds)

    # 3. coarse tip and axis: mean position of the 0.5 % of region pixels farthest from
    #    the base (a mean of many pixels is less noisy than the single farthest pixel)
    ry, rx = np.nonzero(region)
    dist = np.hypot(rx - bx, ry - by)
    far = dist >= np.percentile(dist, 99.5)
    tip0 = np.array([rx[far].mean(), ry[far].mean()])
    axis = tip0 - np.array([bx, by])
    L0 = np.linalg.norm(axis)                    # coarse length
    u = axis / L0                                # unit vector along the shadow
    v = np.array([-u[1], u[0]])                  # perpendicular (u turned by 90 degrees)

    # 4. edge strength along the axis, sub-pixel peak. The tip is where the brightness
    #    changes fastest along the axis, i.e. where |grad I| peaks. |grad I| is sampled at
    #    the points base + s u, for s from L0 - window to L0 + window in steps of 0.1 px.
    _, _, mag = sobel(gray)
    step = 0.1
    s = np.arange(max(L0 - window, 1.0), L0 + window, step)
    prof = np.zeros_like(s)
    for o in np.linspace(-1.5, 1.5, 7):           # average a narrow band across the axis
        # 7 parallel lines, shifted sideways by o v (o from -1.5 to 1.5 px), to reduce noise
        prof += bilinear(mag, bx + s * u[0] + o * v[0], by + s * u[1] + o * v[1])
    prof /= 7
    j = int(np.argmax(prof))                      # best sample
    # Parabola through the samples a, b0, c at offsets -1, 0, +1 (in units of step):
    #   p(x) = b0 + (c - a)/2 x + (a - 2 b0 + c)/2 x^2,   p'(x) = 0  =>  x = (a - c) / (2 (a - 2 b0 + c)).
    # b0 is the largest of the three, so a - 2 b0 + c < 0 and the shift is at most half a step.
    if 0 < j < len(prof) - 1:
        a, b0, c = prof[j - 1], prof[j], prof[j + 1]
        den = a - 2 * b0 + c
        shift = 0.5 * (a - c) / den if den != 0 else 0.0
    else:
        shift = 0.0                               # peak at the end of the window: no neighbours
    L = s[j] + shift * step                       # refined length, pixels of the reduced image

    return {
        "length_px": L * f,                       # back to original pixels
        "tip_xy": (np.array([bx, by]) + L * u) * f,
        "direction": u,
        "factor": f,
        "work": img, "labels": labels, "mask": region, "edges": mag,
        "profile_s": s, "profile": prof, "base_work": (bx, by), "L_work": L, "centers": C,
    }
