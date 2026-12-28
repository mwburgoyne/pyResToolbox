"""Every root of a function that is known at scanned points: where two curves cross,
twice between two of the points included. Pure Python twin of src/crossings.rs; the
two take the same steps.

The scan gives the changes of sign. Between two points where the slope of the scan leaves
room for the curves to cross and cross back, more points are taken, and where the scan
comes close to zero the least distance is searched. Least distance and roots are searched
by the methods of R. P. Brent, Algorithms for Minimization without Derivatives,
Prentice-Hall, 1973 (chapters 4 and 5). A step of the function through zero ends in a
bracket at the step.
"""
import math

from pyrestoolbox._accelerator import RUST_AVAILABLE as _RUST_AVAILABLE
if _RUST_AVAILABLE:
    from pyrestoolbox import _native as _rust

_XTOL = 1e-5        # width of the bracket and distance from zero at which a root is accepted
_FTOL = 1e-4
_MIN_TOL = 0.05     # width to which a least distance is searched
_TAIL = 4           # points added between the last scanned one and the limit
_ROOM = 0.2         # share of the farthest reach beyond zero that is let go
_NARROW = 0.2       # share of a step of the scan below which nothing more is looked for
_GOLD = 0.381966011250105
_EPS = 2.220446049250313e-16


def crossings(scan, beyond, f):
    """Roots of f as (x, falling, index), lowest x first.

    scan: [(x, f(x))] in rising x. beyond: None, or (limit, end) where the search goes on
    from the last scanned point to limit, closer and closer towards end. f gives NaN where
    it has no value; what it raises passes through. falling is True where f goes from
    positive to negative with rising x; index counts the changes of sign from the lowest x,
    so a change without a root (no value inside it) leaves a gap.
    """
    scan = [(float(x), float(v)) for x, v in scan]
    if _RUST_AVAILABLE:
        return _rust.crossings_rust(scan, beyond, f)
    return _crossings_py(scan, beyond, f)


def _crossings_py(scan, beyond, f):
    points = list(scan)
    if points and beyond is not None:
        limit, end = beyond
        points += [(x, float(f(x))) for x in _tail(points[-1][0], limit, end)]
    slopes = [abs((q[1] - p[1]) / (q[0] - p[0])) for p, q in zip(points, points[1:])]
    changes = []
    for i, (p, q) in enumerate(zip(points, points[1:])):
        steep = max((s for s in slopes[max(i - 1, 0):i + 2] if not math.isnan(s)), default=math.nan)
        _between(p, q, steep, _NARROW * (q[0] - p[0]), f, changes)
    # The least distance around a point nearer to zero than its neighbours, where nothing
    # was found on either side of it
    for left, mid, right in zip(points, points[1:], points[2:]):
        if any(left[0] <= c[0] <= right[0] for c in changes):
            continue
        m = _sign_change(left, mid, right, f)
        if m is not None:
            a, b = (left, mid) if m[0] < mid[0] else (mid, right)
            _between(a, m, math.nan, 0.0, f, changes)
            _between(m, b, math.nan, 0.0, f, changes)
    changes.sort(key=lambda c: c[0])
    return [(root, falling, k) for k, (_, root, falling) in enumerate(changes) if root is not None]


def _leave_room(steep, narrow, width, a, b):
    """Whether a function no steeper than steep could reach zero and come back between two
    points of one sign: only where the distances of the two from zero leave room for it
    (S. A. Piyavskii, USSR Comp. Math. Math. Phys. 12(4), 1972; B. O. Shubert, SIAM J.
    Numer. Anal. 9(3), 1972)."""
    return width > narrow and abs(a) + abs(b) < (1.0 - _ROOM) * steep * width


def _between(p, q, steep, narrow, f, out):
    """Adds every change of sign found between two points to out as (place, root or None,
    falling). steep is the steepest slope of the scan here and next to here; nothing more
    is looked for in less than narrow."""
    if math.isnan(p[1]) or math.isnan(q[1]):
        return
    up = p[1] >= 0
    if up == (q[1] >= 0):
        if _leave_room(steep, narrow, q[0] - p[0], p[1], q[1]):
            # The value where it could go farthest beyond zero
            x = (p[0] + q[0]) / 2.0 + (abs(p[1]) - abs(q[1])) / (2.0 * steep)
            m = (x, float(f(x)))
            _between(p, m, steep, narrow, f, out)
            _between(m, q, steep, narrow, f, out)
        return
    x = _root(p, q, f)
    if x is None:
        out.append(((p[0] + q[0]) / 2.0, None, up))
        return
    # The change may be one of three: the sign beside the root tells which
    falling = up
    if _leave_room(steep, narrow, x - p[0], p[1], 0.0) and x - p[0] > 2.0 * _MIN_TOL:
        m = (x - _MIN_TOL, float(f(x - _MIN_TOL)))
        if not math.isnan(m[1]):
            falling = m[1] >= 0
            _between(p, m, steep, narrow, f, out)
    if _leave_room(steep, narrow, q[0] - x, 0.0, q[1]) and q[0] - x > 2.0 * _MIN_TOL:
        m = (x + _MIN_TOL, float(f(x + _MIN_TOL)))
        if not math.isnan(m[1]):
            falling = m[1] < 0
            _between(m, q, steep, narrow, f, out)
    out.append((x, x, falling))


def _tail(last, limit, end):
    """Points up to limit, evenly spaced in the logarithm of the distance to end."""
    d0, d1 = end - last, end - limit
    if not 0 < d1 < 0.999 * d0:
        return []
    return [end - d0 * (d1 / d0) ** (j / _TAIL) for j in range(1, _TAIL + 1)]


def _parabola(best, second, third, before, lo, hi):
    """Step from best to the lowest point of a parabola; None where it is not to be used."""
    if not (abs(before) > _MIN_TOL and math.isfinite(second[1]) and math.isfinite(third[1])):
        return None
    r = (best[0] - second[0]) * (best[1] - third[1])
    q = (best[0] - third[0]) * (best[1] - second[1])
    p = (best[0] - third[0]) * q - (best[0] - second[0]) * r
    q = 2.0 * (r - q)
    if q == 0:
        return None
    s = p / q
    return s if abs(s) < abs(before) / 2 and lo < best[0] + s < hi else None


def _sign_change(left, mid, right, f):
    """A point between left and right with the other sign, where mid is no farther from
    zero than they are and all have one sign; None otherwise. Brent's search for a minimum
    of the distance, from mid; a point without a value counts as far away."""
    up = mid[1] >= 0

    def beside(v):
        return math.isnan(v) or ((v >= 0) == up and abs(v) >= abs(mid[1]))
    if math.isnan(mid[1]) or not beside(left[1]) or not beside(right[1]):
        return None
    lo, hi = left[0], right[0]
    best = second = third = (mid[0], abs(mid[1]))
    step = before = hi - lo
    for _ in range(40):
        centre = (lo + hi) / 2
        if abs(best[0] - centre) <= 2 * _MIN_TOL - (hi - lo) / 2:
            break
        s = _parabola(best, second, third, before, lo, hi)
        if s is None:
            before = hi - best[0] if best[0] < centre else lo - best[0]
            step = _GOLD * before
        else:
            before, step = step, s
        x = best[0] + (step if abs(step) >= _MIN_TOL else math.copysign(_MIN_TOL, step))
        v = float(f(x))
        if not math.isnan(v) and (v >= 0) != up:
            return x, v
        new = (x, math.inf if math.isnan(v) else abs(v))
        lo, hi, best, second, third = _with_point(new, lo, hi, best, second, third)
    return None


def _with_point(new, lo, hi, best, second, third):
    """Interval and the three best points of the search for a minimum after a new point."""
    x = new[0]
    if new[1] <= best[1]:
        lo, hi = (best[0], hi) if x >= best[0] else (lo, best[0])
        return lo, hi, new, best, second
    lo, hi = (x, hi) if x < best[0] else (lo, x)
    if new[1] <= second[1] or second[0] == best[0]:
        return lo, hi, best, new, second
    if new[1] <= third[1] or third[0] in (best[0], second[0]):
        third = new
    return lo, hi, best, second, third


def _interpolated(a, b, c, half, before, tol):
    """Step from b by a line through a and b or an inverse parabola through a, b and c;
    None where halving the bracket is the better step."""
    s = b[1] / a[1]
    if a[0] == c[0]:
        p, q = 2.0 * half * s, 1.0 - s
    else:
        q, r = a[1] / c[1], b[1] / c[1]
        p = s * (2.0 * half * q * (q - r) - (b[0] - a[0]) * (r - 1.0))
        q = (q - 1.0) * (r - 1.0) * (s - 1.0)
    if p > 0:
        q = -q
    else:
        p = -p
    return p / q if 2.0 * p < min(3.0 * half * q - abs(tol * q), abs(before * q)) else None


def _root(p, q, f):
    """The root between two points of different sign by Brent's method; None where f has no
    value on the way."""
    # b is the best point, c the other end of the bracket, a the best point before
    a, b = p, q
    c = a
    step = before = b[0] - a[0]
    for i in range(200):
        if (b[1] >= 0) == (c[1] >= 0):
            c = a
            step = before = b[0] - a[0]
        if abs(c[1]) < abs(b[1]):
            a, b, c = b, c, b
        half = (c[0] - b[0]) / 2
        tol = 2 * _EPS * abs(b[0]) + _XTOL / 2
        if abs(b[1]) <= _FTOL or abs(half) <= tol:
            return b[0]
        s = None
        # At a step of f interpolation gains little: halves only after a while
        if i < 60 and abs(before) >= tol and abs(a[1]) > abs(b[1]):
            s = _interpolated(a, b, c, half, before, tol)
        before, step = (half, half) if s is None else (step, s)
        a = b
        x = b[0] + (step if abs(step) > tol else math.copysign(tol, half))
        b = (x, float(f(x)))
        if math.isnan(b[1]):
            return None
    return None
