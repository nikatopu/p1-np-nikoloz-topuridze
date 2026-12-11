"""Interpolation, numerical differentiation and minimum finding, in numpy only.

The photos give a handful of samples (t_j, L_j): clock time and shadow length. The
classes below turn them into a smooth function L(t), whose minimum is solar noon.

- Natural cubic spline: tridiagonal system for the second derivatives M_i,
  solved by the Thomas algorithm (course session 6.4).
- Barycentric Lagrange interpolation (course session 6.2), with the nodes rescaled
  to [-1, 1] so the weights stay in a safe floating-point range.
- Least-squares polynomial fit (approximation of data): smooths noise instead of
  passing through every point. Solved by QR, never by the normal equations.
- Central differences (course session on numerical differentiation).
- find_min: global search on a grid, then bisection on f'(t) = 0.

All three curve classes have the same interface: f(t) evaluates the curve (t may be a
number or an array) and f.deriv(t) evaluates its derivative.
"""
import numpy as np


def thomas(a, b, c, d):
    """Solve a tridiagonal system. a: sub-diagonal (a[0] unused), b: diagonal,
    c: super-diagonal (c[-1] unused), d: right-hand side. About 8N operations.

    Row i of the system (i = 0..N-1) reads
        a[i] x[i-1] + b[i] x[i] + c[i] x[i+1] = d[i];
    row 0 has no x[-1] and row N-1 has no x[N], hence the unused entries.

    It is Gaussian elimination that only touches the three non-zero diagonals.
      Forward sweep: row i-1 has already been divided by its pivot, so it reads
        x[i-1] + cp[i-1] x[i] = dp[i-1].
      Subtracting a[i] times it from row i removes x[i-1]:
        (b[i] - a[i] cp[i-1]) x[i] + c[i] x[i+1] = d[i] - a[i] dp[i-1],
      and dividing by the new pivot m = b[i] - a[i] cp[i-1] gives
        x[i] + cp[i] x[i+1] = dp[i],   cp[i] = c[i] / m,   dp[i] = (d[i] - a[i] dp[i-1]) / m.
      Back substitution: the last row is just x[N-1] = dp[N-1], and going upwards each
      row gives x[i] = dp[i] - cp[i] x[i+1].
    Cost O(N), against O(N^3) for elimination on the full matrix. No pivoting is needed
    when the matrix is strictly diagonally dominant (|b[i]| > |a[i]| + |c[i]|), as the
    spline matrix is: then every pivot m is non-zero and the method is stable.
    """
    n = len(b)
    cp = np.zeros(n, dtype=b.dtype)            # modified super-diagonal c'
    dp = np.zeros(n, dtype=b.dtype)            # modified right-hand side d'
    cp[0] = c[0] / b[0]                        # row 0 divided by its pivot b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):                      # forward sweep
        m = b[i] - a[i] * cp[i - 1]            # pivot after eliminating x[i-1]
        cp[i] = c[i] / m if i < n - 1 else 0.0  # the last row has no x[i+1]
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = np.zeros(n, dtype=b.dtype)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):             # back substitution
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


class NaturalSpline:
    """Natural cubic spline s with s''(x_0) = s''(x_n) = 0.

    s is a cubic polynomial on each interval [x_i, x_{i+1}], passes through every data
    point, and s, s', s'' are continuous at the nodes. Of all twice-differentiable
    functions through the data it has the least "bending energy", the integral of s''(t)^2.

    Unknowns: the second derivatives M_i = s''(x_i). On each piece s is cubic, so s'' is
    linear there and is fixed by M_i and M_{i+1}. Integrating twice and imposing
    s(x_i) = y_i, s(x_{i+1}) = y_{i+1} gives the piece in closed form (see __call__).
    Asking s' to be continuous at every interior node x_i (i = 1..n-1) gives one linear
    equation per node, with h_i = x_{i+1} - x_i:
        h_{i-1}/6 M_{i-1} + (h_{i-1} + h_i)/3 M_i + h_i/6 M_{i+1}
            = (y_{i+1} - y_i)/h_i - (y_i - y_{i-1})/h_{i-1}
    (right-hand side: the change of slope between the two chords that meet at x_i).
    The natural end conditions M_0 = M_n = 0 close the system: n-1 equations for
    M_1..M_{n-1}. It is tridiagonal and strictly diagonally dominant, because
    (h_{i-1} + h_i)/3 > h_{i-1}/6 + h_i/6, so the Thomas algorithm solves it safely.

    Accuracy for smooth data: error O(h^4) away from the ends; near the ends only O(h^2),
    because the true curve does not have zero curvature there as the natural spline assumes.
    """

    def __init__(self, x, y, dtype=np.float64):
        self.x = np.asarray(x, dtype=dtype)    # nodes, must be increasing
        self.y = np.asarray(y, dtype=dtype)
        n = len(self.x) - 1                    # number of intervals
        h = np.diff(self.x)                    # h[i] = x[i+1] - x[i]
        self.h = h
        M = np.zeros(n + 1, dtype=dtype)       # M[0] = M[n] = 0: the natural end conditions
        if n >= 2:                             # with 2 points M = 0 and s is the straight line
            # one equation per interior node i = 1..n-1, stored in row k = i - 1
            a = np.zeros(n - 1, dtype=dtype)
            b = np.zeros(n - 1, dtype=dtype)
            c = np.zeros(n - 1, dtype=dtype)
            d = np.zeros(n - 1, dtype=dtype)
            for k, i in enumerate(range(1, n)):
                a[k] = h[i - 1] / 6                    # coefficient of M_{i-1}
                b[k] = (h[i - 1] + h[i]) / 3           # coefficient of M_i
                c[k] = h[i] / 6                        # coefficient of M_{i+1}
                d[k] = (self.y[i + 1] - self.y[i]) / h[i] - (self.y[i] - self.y[i - 1]) / h[i - 1]
            # a[0] multiplies M_0 and c[-1] multiplies M_n; both are 0, so thomas ignores them
            M[1:n] = thomas(a, b, c, d)
        self.M = M

    def _parts(self, t):
        """For each t: the index i of its interval [x_i, x_{i+1}], the width h = h_i, and
        the distances A = x_{i+1} - t and B = t - x_i to the two ends (A + B = h)."""
        t = np.asarray(t, dtype=self.x.dtype)
        # searchsorted gives the position where t would be inserted among the sorted nodes;
        # minus 1 is the left end of its interval. Clipping makes points outside [x_0, x_n]
        # use the first or the last cubic (extrapolation) instead of a missing interval.
        i = np.clip(np.searchsorted(self.x, t) - 1, 0, len(self.x) - 2)
        h = self.h[i]
        A = self.x[i + 1] - t
        B = t - self.x[i]
        return i, h, A, B

    def __call__(self, t):
        """s(t). On [x_i, x_{i+1}], with A = x_{i+1} - t, B = t - x_i, h = h_i:
            s(t) = M_i A^3/(6h) + M_{i+1} B^3/(6h)
                   + (y_i/h - M_i h/6) A + (y_{i+1}/h - M_{i+1} h/6) B.
        The cubic terms give s'' = (M_i A + M_{i+1} B)/h, the straight line from M_i to
        M_{i+1}. The linear terms are the integration constants, chosen so that
        s(x_i) = y_i (there A = h, B = 0) and s(x_{i+1}) = y_{i+1} (A = 0, B = h).
        """
        i, h, A, B = self._parts(t)
        M, y = self.M, self.y
        return (M[i] * A ** 3 / (6 * h) + M[i + 1] * B ** 3 / (6 * h)
                + (y[i] / h - M[i] * h / 6) * A + (y[i + 1] / h - M[i + 1] * h / 6) * B)

    def deriv(self, t):
        """Exact derivative of the spline.

        __call__ differentiated with dA/dt = -1 and dB/dt = +1:
            s'(t) = -M_i A^2/(2h) + M_{i+1} B^2/(2h)
                    - (y_i/h - M_i h/6) + (y_{i+1}/h - M_{i+1} h/6).
        It is a continuous, piecewise quadratic function, so find_min can bisect on s' = 0.
        """
        i, h, A, B = self._parts(t)
        M, y = self.M, self.y
        return (-M[i] * A ** 2 / (2 * h) + M[i + 1] * B ** 2 / (2 * h)
                - (y[i] / h - M[i] * h / 6) + (y[i + 1] / h - M[i + 1] * h / 6))


class Barycentric:
    """Lagrange interpolating polynomial in the second (true) barycentric form.

    p is the unique polynomial of degree <= n-1 through all n points (x_i, y_i).
    Lagrange form:
        p(t) = sum_i y_i l_i(t),     l_i(t) = prod_{k != i} (t - x_k) / (x_i - x_k).
    With the weights w_i = 1 / prod_{k != i} (x_i - x_k) and l(t) = prod_k (t - x_k),
    each l_i(t) = l(t) w_i / (t - x_i), so
        p(t) = l(t) * sum_i w_i y_i / (t - x_i)                    (first form).
    Interpolating the constant function 1 (all y_i = 1) gives 1 = l(t) * sum_i w_i / (t - x_i).
    Dividing the first form by this, l(t) cancels:
        p(t) = sum_i [w_i / (t - x_i)] y_i  /  sum_i [w_i / (t - x_i)]   (second form).
    Cost: O(n^2) once for the weights, then O(n) per evaluation point. The formula is
    numerically stable (Higham 2004), unlike solving a Vandermonde system for monomial
    coefficients (experiment E5b). A factor common to all w_i cancels in the quotient.

    p is one polynomial of high degree: with equispaced nodes it oscillates near the ends
    of the interval (Runge phenomenon). Chebyshev nodes, denser near the ends, avoid that.
    """

    def __init__(self, x, y, dtype=np.float64):
        x = np.asarray(x, dtype=dtype)
        self.lo, self.hi = x.min(), x.max()
        self.dtype = dtype
        # Affine change of variable [lo, hi] -> [-1, 1]. A polynomial in t is a polynomial of
        # the same degree in s, so p does not change; every weight is multiplied by the same
        # factor (which cancels), and the size of the weights no longer depends on the time unit.
        self.xs = self._scale(x)                 # nodes in [-1, 1]
        self.y = np.asarray(y, dtype=dtype)
        diff = self.xs[:, None] - self.xs[None, :]   # diff[i, k] = x_i - x_k (n x n matrix)
        np.fill_diagonal(diff, 1.0)                  # the k = i factor is left out of the product
        self.w = 1.0 / np.prod(diff, axis=1)     # w_i = 1 / prod_{k != i} (x_i - x_k)

    def _scale(self, t):
        """s = (2t - (lo + hi)) / (hi - lo): lo -> -1, midpoint -> 0, hi -> +1."""
        t = np.asarray(t, dtype=self.dtype)
        return (2 * t - (self.lo + self.hi)) / (self.hi - self.lo)

    def __call__(self, t):
        """p(t) by the second barycentric form, for many points t at once."""
        t = np.atleast_1d(np.asarray(t, dtype=self.dtype))
        s = self._scale(t)
        diff = s[:, None] - self.xs[None, :]     # diff[j, i] = s_j - x_i, one row per point s_j
        exact = diff == 0                        # s_j is a node: w_i / (s_j - x_i) would be 1/0
        diff[exact] = 1.0                        # placeholder; such rows are overwritten below
        tmp = self.w / diff                      # tmp[j, i] = w_i / (s_j - x_i)
        p = (tmp @ self.y) / tmp.sum(axis=1)     # numerator sum / denominator sum, per row
        rows, cols = np.nonzero(exact)
        p[rows] = self.y[cols]                   # at a node, return the data value
        return p

    def deriv(self, t, h=1e-4):
        """Derivative by a central difference (numerical differentiation).

        h = 1e-4 hours = 0.36 s: small enough that the h^2 truncation error is negligible,
        large enough that the round-off error, about eps*|p|/h, stays small (experiment E6).
        """
        return central_diff(self, t, h)


class LeastSquaresPoly:
    """Least-squares polynomial of a given degree: minimise ||V c - y||_2.

    Model: p(s) = c_0 + c_1 s + ... + c_d s^d (d = deg), s = time rescaled to [-1, 1].
    With m points and m > d + 1 there are more equations p(s_j) = y_j than unknowns, so in
    general no polynomial passes through every point. Instead c minimises the sum of
    squared residuals  sum_j (p(s_j) - y_j)^2 = ||V c - y||^2,  where V is the m x (d+1)
    Vandermonde matrix V[j, k] = s_j^k.

    Times are rescaled to [-1, 1] (keeps V well conditioned, see experiment E5)
    and the system is solved with a QR factorisation V = QR, c = R^-1 Q^T y,
    which avoids squaring the condition number as the normal equations would.
    Why QR gives the minimiser: Q has orthonormal columns and R is upper triangular, and
        ||V c - y||^2 = ||R c - Q^T y||^2 + ||y - Q Q^T y||^2.
    The second term does not depend on c; the first is zero when R c = Q^T y.
    The normal equations V^T V c = V^T y give the same c in exact arithmetic, but
    cond(V^T V) = cond(V)^2, so in floating point they lose twice as many digits.

    The curve does not go through the points, which averages the noise out. The degree
    trades bias (too low: cannot follow the true curve) against variance (too high:
    follows the noise), see experiment E7.
    """

    def __init__(self, x, y, deg=4, dtype=np.float64):
        x = np.asarray(x, dtype=dtype)
        y = np.asarray(y, dtype=dtype)
        self.dtype = dtype
        self.lo, self.hi = x.min(), x.max()
        # deg + 1 coefficients need at least deg + 1 points; with exactly that many the fit
        # interpolates (residual 0)
        self.deg = min(deg, len(x) - 1)
        V = np.vander(self._scale(x), self.deg + 1, increasing=True)   # columns 1, s, s^2, ..., s^d
        Q, R = np.linalg.qr(V)                 # reduced QR: Q is m x (d+1), R is (d+1) x (d+1)
        self.c = np.linalg.solve(R, Q.T @ y)   # solve R c = Q^T y
        self.residual = float(np.linalg.norm(V @ self.c - y))   # ||V c - y||_2, what the fit leaves out

    def _scale(self, t):
        """s = (2t - (lo + hi)) / (hi - lo), so the data's time range maps to [-1, 1]."""
        return (2 * np.asarray(t, dtype=self.dtype) - (self.lo + self.hi)) / (self.hi - self.lo)

    def __call__(self, t):
        """p(t) by Horner's rule: p = c_0 + s (c_1 + s (c_2 + ... + s c_d)).
        d multiplications and d additions, no powers s^k computed."""
        s = self._scale(t)
        p = np.zeros_like(s) + self.c[-1]      # start from c_d (an array shaped like s)
        for ck in self.c[-2::-1]:              # Horner's rule: c_{d-1}, ..., c_0
            p = p * s + ck
        return p

    def deriv(self, t):
        """Exact derivative, with the chain rule for the rescaling.

        dp/ds = sum_{k>=1} k c_k s^(k-1), a polynomial with coefficients dc_{k-1} = k c_k,
        evaluated by Horner's rule. Since s = (2t - lo - hi) / (hi - lo), ds/dt = 2 / (hi - lo),
        and dp/dt = dp/ds * ds/dt.
        """
        s = self._scale(t)
        dc = self.c[1:] * np.arange(1, len(self.c))   # [1 c_1, 2 c_2, ..., d c_d]
        p = np.zeros_like(s) + dc[-1]
        for ck in dc[-2::-1]:
            p = p * s + ck
        return p * 2 / (self.hi - self.lo)


def central_diff(f, t, h):
    """f'(t) ~ (f(t+h) - f(t-h)) / 2h, error O(h^2) plus round-off ~ eps/h.

    Taylor expansion: f(t +- h) = f +- h f' + h^2/2 f'' +- h^3/6 f''' + O(h^4).
    In the difference the even terms cancel: f(t+h) - f(t-h) = 2h f' + h^3/3 f''' + O(h^5),
    so  (f(t+h) - f(t-h)) / 2h = f'(t) + h^2/6 f'''(t) + O(h^4)   (truncation error ~ h^2).
    But each value f(t +- h) carries a rounding error of about eps*|f| (eps = machine
    epsilon), and their difference is divided by 2h: the round-off error is about eps*|f|/h.
    Total error ~ h^2 |f'''|/6 + eps |f|/h, smallest at h = (3 eps |f| / |f'''|)^(1/3),
    i.e. h of order eps^(1/3). Larger h: truncation dominates; smaller h: round-off
    dominates (experiment E6).
    """
    return (f(np.asarray(t) + h) - f(np.asarray(t) - h)) / (2 * h)


def find_min(f, df, a, b, ngrid=4000, iters=80):
    """Minimum of f on [a, b]: best grid point, then bisection on df = 0.

    Returns (t_min, f(t_min), interior) where interior is False if the minimum
    lies on the boundary (no sign change of the derivative found).

    Step 1, global: evaluate f at ngrid equally spaced points and keep the smallest. This
      finds the global minimum to within one grid step (3 h / 4000, about 2.7 s), even when
      f has several local minima (the wiggles of a high-degree polynomial); a purely local
      method could converge to the wrong one.
    Step 2, local: around the best grid point t_i take the bracket [t_{i-1}, t_{i+1}]. At an
      interior minimum f' < 0 on the left and f' > 0 on the right; f' is continuous, so by
      the intermediate value theorem it has a zero in between. Bisection halves the bracket
      and keeps the half where f' still changes sign. After k steps the bracket is
      2 * (grid step) / 2^k wide: the error halves at every step (linear convergence).
      Double precision is reached after about 40 steps; later steps change nothing.
    """
    t = np.linspace(a, b, ngrid)
    v = f(t)
    i = int(np.argmin(v))                       # best grid point
    lo = t[max(i - 1, 0)]                       # bracket: its two neighbours (clipped at the ends)
    hi = t[min(i + 1, ngrid - 1)]
    # np.ravel(...)[0]: the curves return arrays, here a plain number is needed
    dlo, dhi = float(np.ravel(df(lo))[0]), float(np.ravel(df(hi))[0])
    if not (dlo < 0 < dhi):                     # no sign change: the minimum is at a or b
        return float(t[i]), float(v[i]), False
    for _ in range(iters):                      # bisection, keeping f'(lo) < 0 <= f'(hi)
        m = 0.5 * (lo + hi)
        if float(np.ravel(df(m))[0]) < 0:       # f still decreasing at m: the zero is to the right
            lo = m
        else:                                   # f increasing (or flat) at m: the zero is at m or left of it
            hi = m
    tm = 0.5 * (lo + hi)                        # midpoint of the final bracket
    return float(tm), float(np.ravel(f(tm))[0]), True
