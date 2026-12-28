//! Every root of a function that is known at scanned points: where two curves cross, twice between two of the points included.
//!
//! The scan gives the changes of sign. Between two points where the slope of the scan leaves room for the curves to cross and cross back,
//! more points are taken, and where the scan comes close to zero the least distance is searched. Least distance and roots are searched by
//! the methods of R. P. Brent, Algorithms for Minimization without Derivatives, Prentice-Hall, 1973 (chapters 4 and 5). A step of the
//! function through zero ends in a bracket at the step.

use pyo3::prelude::*;

/// Width of the bracket and distance from zero at which a root is accepted.
const XTOL: f64 = 1e-5;
const FTOL: f64 = 1e-4;
/// Width to which a least distance is searched.
const MIN_TOL: f64 = 0.05;
/// Points added between the last scanned one and the limit.
const TAIL: i32 = 4;
/// Share of the farthest reach beyond zero that is let go, and the width, as a share of the step of the scan, below which nothing more is
/// looked for: they weigh the crossings lost against the values taken.
const ROOM: f64 = 0.2;
const NARROW: f64 = 0.2;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Root {
    pub x: f64,
    /// The function goes from positive to negative with rising x.
    pub falling: bool,
    /// Which change of sign this is, from the lowest x. A change without a root (no value inside it) leaves a gap in the numbers.
    pub index: usize,
}

/// Zero counts as positive, so that a root at a scanned point is one change of sign; NaN has no sign.
fn positive(v: f64) -> bool {
    v >= 0.0
}

/// Points beyond the last scanned x up to `limit`, evenly spaced in the logarithm of the distance to `end`.
fn tail(last: f64, limit: f64, end: f64) -> Vec<f64> {
    let (d0, d1) = (end - last, end - limit);
    if !(d1 > 0.0 && d1 < 0.999 * d0) {
        return Vec::new();
    }
    (1..=TAIL).map(|j| end - d0 * (d1 / d0).powf(j as f64 / TAIL as f64)).collect()
}

/// Roots of `f`, lowest x first. `scan` holds (x, f) in rising x; `beyond` is (limit, end) where the search is to go on from the last
/// scanned point to `limit`, closer and closer towards `end`. NaN is a point where f has no value. An error of `f` ends the search.
pub fn crossings<E>(scan: &[(f64, f64)], beyond: Option<(f64, f64)>, mut f: impl FnMut(f64) -> Result<f64, E>) -> Result<Vec<Root>, E> {
    let mut points = scan.to_vec();
    if let (Some(&(last, _)), Some((limit, end))) = (scan.last(), beyond) {
        for x in tail(last, limit, end) {
            points.push((x, f(x)?));
        }
    }
    let slope = |i: usize| -> f64 {
        match (points.get(i), points.get(i + 1)) {
            (Some(p), Some(q)) => ((q.1 - p.1) / (q.0 - p.0)).abs(),
            _ => f64::NAN,
        }
    };
    // f64::max leaves NaN out
    let steep = |i: usize| slope(i).max(slope(i + 1)).max(if i > 0 { slope(i - 1) } else { f64::NAN });
    let mut changes = Vec::new();
    for (i, w) in points.windows(2).enumerate() {
        let limits = Limits { steep: steep(i), narrow: NARROW * (w[1].0 - w[0].0) };
        between(w[0], w[1], &limits, &mut f, &mut changes)?;
    }
    // The least distance around a point nearer to zero than its neighbours, where nothing was found on either side of it
    for w in points.windows(3) {
        if changes.iter().any(|c| c.at >= w[0].0 && c.at <= w[2].0) {
            continue;
        }
        if let Some(m) = sign_change(w[0], w[1], w[2], &mut f)? {
            let (a, b) = if m.0 < w[1].0 { (w[0], w[1]) } else { (w[1], w[2]) };
            let done = Limits { steep: f64::NAN, narrow: 0.0 };
            between(a, m, &done, &mut f, &mut changes)?;
            between(m, b, &done, &mut f, &mut changes)?;
        }
    }
    changes.sort_by(|a, b| a.at.total_cmp(&b.at));
    let roots = changes.iter().enumerate().filter_map(|(index, c)| c.root.map(|x| Root { x, falling: c.falling, index }));
    Ok(roots.collect())
}

struct Change {
    at: f64,
    root: Option<f64>,
    falling: bool,
}

struct Limits {
    /// Steepest slope of the scan here and next to here.
    steep: f64,
    /// Width below which nothing more is looked for.
    narrow: f64,
}

impl Limits {
    /// Whether a function no steeper than `steep` could reach zero and come back between two points of one sign: only where the distances of
    /// the two from zero leave room for it (S. A. Piyavskii, USSR Comp. Math. Math. Phys. 12(4), 1972; B. O. Shubert, SIAM J. Numer. Anal.
    /// 9(3), 1972).
    fn leave_room(&self, width: f64, a: f64, b: f64) -> bool {
        width > self.narrow && self.steep.is_finite() && a.abs() + b.abs() < (1.0 - ROOM) * self.steep * width
    }
}

/// Every change of sign found between two points.
fn between<E>(p: (f64, f64), q: (f64, f64), l: &Limits, f: &mut impl FnMut(f64) -> Result<f64, E>, out: &mut Vec<Change>) -> Result<(), E> {
    if p.1.is_nan() || q.1.is_nan() {
        return Ok(());
    }
    if positive(p.1) == positive(q.1) {
        if !l.leave_room(q.0 - p.0, p.1, q.1) {
            return Ok(());
        }
        // The value where it could go farthest beyond zero
        let x = (p.0 + q.0) / 2.0 + (p.1.abs() - q.1.abs()) / (2.0 * l.steep);
        let m = (x, f(x)?);
        between(p, m, l, f, out)?;
        return between(m, q, l, f, out);
    }
    let Some(x) = root(p, q, f)? else {
        out.push(Change { at: (p.0 + q.0) / 2.0, root: None, falling: positive(p.1) });
        return Ok(());
    };
    // The change may be one of three: the sign beside the root tells which
    let mut falling = positive(p.1);
    if l.leave_room(x - p.0, p.1, 0.0) && x - p.0 > 2.0 * MIN_TOL {
        let m = (x - MIN_TOL, f(x - MIN_TOL)?);
        if !m.1.is_nan() {
            falling = positive(m.1);
            between(p, m, l, f, out)?;
        }
    }
    if l.leave_room(q.0 - x, 0.0, q.1) && q.0 - x > 2.0 * MIN_TOL {
        let m = (x + MIN_TOL, f(x + MIN_TOL)?);
        if !m.1.is_nan() {
            falling = !positive(m.1);
            between(m, q, l, f, out)?;
        }
    }
    out.push(Change { at: x, root: Some(x), falling });
    Ok(())
}

/// A point between `left` and `right` with the other sign, where `mid` is no farther from zero than they are and all have one sign.
/// Brent's search for a minimum of the distance, from `mid`; a point without a value counts as far away.
fn sign_change<E>(left: (f64, f64), mid: (f64, f64), right: (f64, f64), f: &mut impl FnMut(f64) -> Result<f64, E>) -> Result<Option<(f64, f64)>, E> {
    let up = positive(mid.1);
    let beside = |n: f64| n.is_nan() || (positive(n) == up && n.abs() >= mid.1.abs());
    if mid.1.is_nan() || !beside(left.1) || !beside(right.1) {
        return Ok(None);
    }
    const GOLD: f64 = 0.381966011250105;
    let (mut lo, mut hi) = (left.0, right.0);
    // The best point, the second best and the one before that
    let mut best = (mid.0, mid.1.abs());
    let (mut second, mut third) = (best, best);
    let (mut step, mut before) = (hi - lo, hi - lo);
    for _ in 0..40 {
        let centre = (lo + hi) / 2.0;
        if (best.0 - centre).abs() <= 2.0 * MIN_TOL - (hi - lo) / 2.0 {
            break;
        }
        // Parabola through the three points
        let mut parabola = None;
        if before.abs() > MIN_TOL && second.1.is_finite() && third.1.is_finite() {
            let r = (best.0 - second.0) * (best.1 - third.1);
            let q = (best.0 - third.0) * (best.1 - second.1);
            let (p, q) = ((best.0 - third.0) * q - (best.0 - second.0) * r, 2.0 * (r - q));
            let s = p / q;
            if s.is_finite() && s.abs() < before.abs() / 2.0 && best.0 + s > lo && best.0 + s < hi {
                parabola = Some(s);
            }
        }
        (before, step) = match parabola {
            Some(s) => (step, s),
            None => {
                let e = if best.0 < centre { hi - best.0 } else { lo - best.0 };
                (e, GOLD * e)
            }
        };
        let x = best.0 + if step.abs() >= MIN_TOL { step } else { MIN_TOL.copysign(step) };
        let v = f(x)?;
        if !v.is_nan() && positive(v) != up {
            return Ok(Some((x, v)));
        }
        let new = (x, if v.is_nan() { f64::INFINITY } else { v.abs() });
        if new.1 <= best.1 {
            if x >= best.0 { lo = best.0 } else { hi = best.0 }
            (third, second, best) = (second, best, new);
        } else {
            if x < best.0 { lo = x } else { hi = x }
            if new.1 <= second.1 || second.0 == best.0 {
                (third, second) = (second, new);
            } else if new.1 <= third.1 || third.0 == best.0 || third.0 == second.0 {
                third = new;
            }
        }
    }
    Ok(None)
}

/// The root between two points of different sign by Brent's method; none where f has no value on the way.
fn root<E>(p: (f64, f64), q: (f64, f64), f: &mut impl FnMut(f64) -> Result<f64, E>) -> Result<Option<f64>, E> {
    // `b` is the best point, `c` the other end of the bracket, `a` the best point before
    let (mut a, mut b) = (p, q);
    let mut c = a;
    let (mut step, mut before) = (b.0 - a.0, b.0 - a.0);
    for i in 0..200 {
        if positive(b.1) == positive(c.1) {
            c = a;
            step = b.0 - a.0;
            before = step;
        }
        if c.1.abs() < b.1.abs() {
            (a, b, c) = (b, c, b);
        }
        let half = (c.0 - b.0) / 2.0;
        let tol = 2.0 * f64::EPSILON * b.0.abs() + XTOL / 2.0;
        if b.1.abs() <= FTOL || half.abs() <= tol {
            return Ok(Some(b.0));
        }
        let mut next = None;
        // At a step of f interpolation gains little: halves only after a while
        if i < 60 && before.abs() >= tol && a.1.abs() > b.1.abs() {
            let s = b.1 / a.1;
            let (mut p, mut q) = if a.0 == c.0 {
                (2.0 * half * s, 1.0 - s)
            } else {
                let (q, r) = (a.1 / c.1, b.1 / c.1);
                (s * (2.0 * half * q * (q - r) - (b.0 - a.0) * (r - 1.0)), (q - 1.0) * (r - 1.0) * (s - 1.0))
            };
            if p > 0.0 { q = -q } else { p = -p }
            if 2.0 * p < (3.0 * half * q - (tol * q).abs()).min((before * q).abs()) {
                next = Some(p / q);
            }
        }
        (before, step) = next.map_or((half, half), |s| (step, s));
        a = b;
        b.0 += if step.abs() > tol { step } else { tol.copysign(half) };
        b.1 = f(b.0)?;
        if b.1.is_nan() {
            return Ok(None);
        }
    }
    Ok(None)
}

/// `crossings` for Python: the roots as (x, falling, index). `f` takes x and gives a number, NaN where it has no value; what it raises
/// passes through.
#[pyfunction]
#[pyo3(signature = (scan, beyond, f))]
pub fn crossings_rust(scan: Vec<(f64, f64)>, beyond: Option<(f64, f64)>, f: &Bound<'_, PyAny>) -> PyResult<Vec<(f64, bool, usize)>> {
    let roots = crossings(&scan, beyond, |x| f.call1((x,))?.extract::<f64>())?;
    Ok(roots.iter().map(|r| (r.x, r.falling, r.index)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all(f: impl Fn(f64) -> f64, xs: &[f64], beyond: Option<(f64, f64)>) -> (Vec<Root>, usize) {
        let scan: Vec<(f64, f64)> = xs.iter().map(|&x| (x, f(x))).collect();
        let mut n = 0;
        let r = crossings(&scan, beyond, |x| {
            n += 1;
            Ok::<f64, ()>(f(x))
        });
        (r.unwrap(), n)
    }

    #[test]
    fn two_roots_between_two_points() {
        let xs: Vec<f64> = (0..11).map(|i| 100.0 * i as f64).collect();
        for s in [1.0, -1.0] {
            // Roots at 440 and 455, none of the scanned points between them
            let (r, n) = all(|x| s * (x - 440.0) * (x - 455.0), &xs, None);
            assert_eq!(r.len(), 2, "{r:?}");
            assert!((r[0].x - 440.0).abs() < 1e-4 && (r[1].x - 455.0).abs() < 1e-4, "{r:?}");
            assert_eq!((r[0].falling, r[1].falling, r[0].index, r[1].index), (s > 0.0, s < 0.0, 0, 1));
            assert!(n < 40, "{n}");
        }
        // Close, but no root
        assert_eq!(all(|x| (x - 447.0).powi(2) + 1.0, &xs, None).0, []);
    }

    #[test]
    fn two_roots_beside_a_change_of_sign() {
        // Falls through zero at 540, turns at 580, is back at 620 and falls through zero again at 860
        let f = |x: f64| if x < 580.0 { 540.0 - x } else if x < 660.0 { x - 620.0 } else { 0.2 * (860.0 - x) };
        let xs: Vec<f64> = (0..11).map(|i| 100.0 * i as f64).collect();
        for s in [1.0, -1.0] {
            let (r, n) = all(|x| s * f(x), &xs, None);
            assert!(r.len() == 3 && [540.0, 620.0, 860.0].iter().zip(&r).all(|(x, r)| (r.x - x).abs() < 1e-3), "{r:?}");
            // The same from the other side
            let (r, _) = all(|x| s * f(1000.0 - x), &xs, None);
            assert!(r.len() == 3 && n < 60, "{r:?} {n}");
        }
        // A bend without a root takes one value more
        let (r, n) = all(|x| if x < 250.0 { 300.0 - x } else { 50.0 * (1000.0 - x) / 750.0 + 1.0 }, &xs, None);
        assert!(r.is_empty() && n < 30, "{r:?} {n}");
    }

    #[test]
    fn three_roots_in_one_interval() {
        let f = |x: f64| if x < 440.0 { 420.0 - x } else if x < 470.0 { x - 460.0 } else { 0.5 * (490.0 - x) };
        let xs: Vec<f64> = (0..11).map(|i| 100.0 * i as f64).collect();
        for s in [1.0, -1.0] {
            let (r, n) = all(|x| s * f(x), &xs, None);
            assert!(r.len() == 3 && [420.0, 460.0, 490.0].iter().zip(&r).all(|(x, r)| (r.x - x).abs() < 1e-3) && n < 60, "{r:?} {n}");
            assert_eq!(r.iter().map(|r| (r.falling, r.index)).collect::<Vec<_>>(), [(s > 0.0, 0), (s < 0.0, 1), (s > 0.0, 2)]);
        }
    }

    #[test]
    fn a_step_ends_at_the_step() {
        let (r, n) = all(|x| if x < 333.3 { 5.0 } else { -7.0 }, &[0.0, 1000.0], None);
        assert!(r.len() == 1 && (r[0].x - 333.3).abs() < 2e-5 && n < 100, "{r:?} {n}");
    }

    #[test]
    fn a_root_at_a_scanned_point_is_one_root() {
        for s in [1.0, -1.0] {
            let (r, _) = all(|x| s * (x - 200.0), &[0.0, 100.0, 200.0, 300.0], None);
            assert!(r.len() == 1 && (r[0].x - 200.0).abs() < 1e-4 && r[0].falling == (s < 0.0), "{r:?}");
        }
    }

    #[test]
    fn beyond_the_scan_and_beside_points_without_a_value() {
        // The root is 1 before the end, the last scanned point 100 before it
        let (r, _) = all(|x| 999.0 - x, &[0.0, 450.0, 900.0], Some((999.9, 1000.0)));
        assert!(r.len() == 1 && (r[0].x - 999.0).abs() < 1e-4 && r[0].falling, "{r:?}");
        assert_eq!(all(|x| 999.0 - x, &[0.0, 450.0, 900.0], None).0, []);
        let holes = |x: f64| if x < 150.0 { f64::NAN } else { (x - 240.0) * (x - 260.0) };
        let (r, _) = all(holes, &[0.0, 100.0, 200.0, 300.0, 400.0], None);
        assert!(r.len() == 2 && (r[0].x - 240.0).abs() < 1e-4 && (r[1].x - 260.0).abs() < 1e-4, "{r:?}");
    }

    #[test]
    fn an_error_passes_through() {
        assert_eq!(crossings(&[(0.0, 1.0), (1.0, -1.0)], None, |_| Err("no")), Err("no"));
    }
}
