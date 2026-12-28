"""Every root of a function that is known at scanned points: where two curves cross,
twice between two of the points included. Pure Python twin of src/crossings.rs; the
two take the same steps.

The scan gives the changes of sign. Where it comes close to zero without one, or bends on
the way to one, the least distance is searched, as the curves may cross and cross back there. Both searches are
those of R. P. Brent, Algorithms for Minimization without Derivatives, Prentice-Hall,
1973 (chapters 4 and 5). A step of the function through zero ends in a bracket at the
step.
"""
import math

from pyrestoolbox._accelerator import RUST_AVAILABLE as _RUST_AVAILABLE
if _RUST_AVAILABLE:
    from pyrestoolbox import _native as _rust

_XTOL = 1e-5        # width of the bracket and distance from zero at which a root is accepted
_FTOL = 1e-4
_MIN_TOL = 0.05     # width to which a least distance is searched
_TAIL = 4           # points added between the last scanned one and the limit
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
    found = []
    for w in zip(points, points[1:], points[2:]):
        found += [_sign_change(*w, f), _bend(*w, f), _bend(*w[::-1], f)]
    points = sorted(points + [p for p in found if p is not None], key=lambda p: p[0])
    changes = [(p, q) for p, q in zip(points, points[1:])
               if not (math.isnan(p[1]) or math.isnan(q[1])) and (p[1] >= 0) != (q[1] >= 0)]
    roots = [(_root(p, q, f), p[1] >= 0, k) for k, (p, q) in enumerate(changes)]
    return [r for r in roots if r[0] is not None]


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
        if new[1] <= best[1]:
            lo, hi = (best[0], hi) if x >= best[0] else (lo, best[0])
            third, second, best = second, best, new
        else:
            lo, hi = (x, hi) if x < best[0] else (lo, x)
            if new[1] <= second[1] or second[0] == best[0]:
                third, second = second, new
            elif new[1] <= third[1] or third[0] in (best[0], second[0]):
                third = new
    return None


def _bend(before, near, far, f):
    """A point of the other sign between near and far, which have one sign, where f heads
    for zero from before to near and would be there ahead of far, but far is nearer to zero
    without a change of sign: f bends in between, and may have turned back from beyond
    zero. One value at the place where the line reaches zero tells whether a least distance
    is to be searched."""
    up = near[1] >= 0
    if (any(math.isnan(p[1]) or (p[1] >= 0) != up for p in (before, near, far))
            or not abs(far[1]) < abs(near[1]) < abs(before[1])):
        return None
    x = near[0] - near[1] * (near[0] - before[0]) / (near[1] - before[1])
    left, right = sorted((near, far), key=lambda p: p[0])
    if not left[0] < x < right[0]:
        return None
    v = float(f(x))
    if not math.isnan(v) and (v >= 0) != up:
        return x, v
    return _sign_change(left, (x, v), right, f)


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
