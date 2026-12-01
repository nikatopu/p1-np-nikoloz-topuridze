"""Interpolation, numerical differentiation and minimum finding, in numpy only.

- Natural cubic spline: tridiagonal system for the second derivatives M_i,
  solved by the Thomas algorithm (course session 6.4).
- Barycentric Lagrange interpolation (course session 6.2), with the nodes rescaled
  to [-1, 1] so the weights stay in a safe floating-point range.
- Least-squares polynomial fit (approximation of data): smooths noise instead of
  passing through every point. Solved by QR, never by the normal equations.
- Central differences (course session on numerical differentiation).
"""
import numpy as np


def thomas(a, b, c, d):
    """Solve a tridiagonal system. a: sub-diagonal (a[0] unused), b: diagonal,
    c: super-diagonal (c[-1] unused), d: right-hand side. About 8N operations."""
    n = len(b)
    cp = np.zeros(n, dtype=b.dtype)
    dp = np.zeros(n, dtype=b.dtype)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):                      # forward sweep
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = np.zeros(n, dtype=b.dtype)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):             # back substitution
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


class NaturalSpline:
    """Natural cubic spline s with s''(x_0) = s''(x_n) = 0."""

    def __init__(self, x, y, dtype=np.float64):
        self.x = np.asarray(x, dtype=dtype)
        self.y = np.asarray(y, dtype=dtype)
        n = len(self.x) - 1
        h = np.diff(self.x)
        self.h = h
        M = np.zeros(n + 1, dtype=dtype)
        if n >= 2:
            a = np.zeros(n - 1, dtype=dtype)
            b = np.zeros(n - 1, dtype=dtype)
            c = np.zeros(n - 1, dtype=dtype)
            d = np.zeros(n - 1, dtype=dtype)
            for k, i in enumerate(range(1, n)):
                a[k] = h[i - 1] / 6
                b[k] = (h[i - 1] + h[i]) / 3
                c[k] = h[i] / 6
                d[k] = (self.y[i + 1] - self.y[i]) / h[i] - (self.y[i] - self.y[i - 1]) / h[i - 1]
            M[1:n] = thomas(a, b, c, d)
        self.M = M

    def _parts(self, t):
        t = np.asarray(t, dtype=self.x.dtype)
        i = np.clip(np.searchsorted(self.x, t) - 1, 0, len(self.x) - 2)
        h = self.h[i]
        A = self.x[i + 1] - t
        B = t - self.x[i]
        return i, h, A, B

    def __call__(self, t):
        i, h, A, B = self._parts(t)
        M, y = self.M, self.y
        return (M[i] * A ** 3 / (6 * h) + M[i + 1] * B ** 3 / (6 * h)
                + (y[i] / h - M[i] * h / 6) * A + (y[i + 1] / h - M[i + 1] * h / 6) * B)

    def deriv(self, t):
        """Exact derivative of the spline."""
        i, h, A, B = self._parts(t)
        M, y = self.M, self.y
        return (-M[i] * A ** 2 / (2 * h) + M[i + 1] * B ** 2 / (2 * h)
                - (y[i] / h - M[i] * h / 6) + (y[i + 1] / h - M[i + 1] * h / 6))


class Barycentric:
    """Lagrange interpolating polynomial in the second (true) barycentric form."""

    def __init__(self, x, y, dtype=np.float64):
        x = np.asarray(x, dtype=dtype)
        self.lo, self.hi = x.min(), x.max()
        self.dtype = dtype
        self.xs = self._scale(x)                 # nodes in [-1, 1]
        self.y = np.asarray(y, dtype=dtype)
        diff = self.xs[:, None] - self.xs[None, :]
        np.fill_diagonal(diff, 1.0)
        self.w = 1.0 / np.prod(diff, axis=1)     # w_i = 1 / prod_{k != i} (x_i - x_k)

    def _scale(self, t):
        t = np.asarray(t, dtype=self.dtype)
        return (2 * t - (self.lo + self.hi)) / (self.hi - self.lo)

    def __call__(self, t):
        t = np.atleast_1d(np.asarray(t, dtype=self.dtype))
        s = self._scale(t)
        diff = s[:, None] - self.xs[None, :]
        exact = diff == 0
        diff[exact] = 1.0
        tmp = self.w / diff
        p = (tmp @ self.y) / tmp.sum(axis=1)
        rows, cols = np.nonzero(exact)
        p[rows] = self.y[cols]                   # at a node, return the data value
        return p

    def deriv(self, t, h=1e-4):
        """Derivative by a central difference (numerical differentiation)."""
        return central_diff(self, t, h)


class LeastSquaresPoly:
    """Least-squares polynomial of a given degree: minimise ||V c - y||_2.

    Times are rescaled to [-1, 1] (keeps V well conditioned, see experiment E5)
    and the system is solved with a QR factorisation V = QR, c = R^-1 Q^T y,
    which avoids squaring the condition number as the normal equations would.
    """

    def __init__(self, x, y, deg=4, dtype=np.float64):
        x = np.asarray(x, dtype=dtype)
        y = np.asarray(y, dtype=dtype)
        self.dtype = dtype
        self.lo, self.hi = x.min(), x.max()
        self.deg = min(deg, len(x) - 1)
        V = np.vander(self._scale(x), self.deg + 1, increasing=True)
        Q, R = np.linalg.qr(V)
        self.c = np.linalg.solve(R, Q.T @ y)
        self.residual = float(np.linalg.norm(V @ self.c - y))

    def _scale(self, t):
        return (2 * np.asarray(t, dtype=self.dtype) - (self.lo + self.hi)) / (self.hi - self.lo)

    def __call__(self, t):
        s = self._scale(t)
        p = np.zeros_like(s) + self.c[-1]
        for ck in self.c[-2::-1]:              # Horner's rule
            p = p * s + ck
        return p

    def deriv(self, t):
        """Exact derivative, with the chain rule for the rescaling."""
        s = self._scale(t)
        dc = self.c[1:] * np.arange(1, len(self.c))
        p = np.zeros_like(s) + dc[-1]
        for ck in dc[-2::-1]:
            p = p * s + ck
        return p * 2 / (self.hi - self.lo)


def central_diff(f, t, h):
    """f'(t) ~ (f(t+h) - f(t-h)) / 2h, error O(h^2) plus round-off ~ eps/h."""
    return (f(np.asarray(t) + h) - f(np.asarray(t) - h)) / (2 * h)


def find_min(f, df, a, b, ngrid=4000, iters=80):
    """Minimum of f on [a, b]: best grid point, then bisection on df = 0.

    Returns (t_min, f(t_min), interior) where interior is False if the minimum
    lies on the boundary (no sign change of the derivative found).
    """
    t = np.linspace(a, b, ngrid)
    v = f(t)
    i = int(np.argmin(v))
    lo = t[max(i - 1, 0)]
    hi = t[min(i + 1, ngrid - 1)]
    dlo, dhi = float(np.ravel(df(lo))[0]), float(np.ravel(df(hi))[0])
    if not (dlo < 0 < dhi):
        return float(t[i]), float(v[i]), False
    for _ in range(iters):
        m = 0.5 * (lo + hi)
        if float(np.ravel(df(m))[0]) < 0:
            lo = m
        else:
            hi = m
    tm = 0.5 * (lo + hi)
    return float(tm), float(np.ravel(f(tm))[0]), True
