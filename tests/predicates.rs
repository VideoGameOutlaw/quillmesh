//! The adaptive predicates against the exact big-integer reference.
mod common;
use common::{circle_point, p};
use quillmesh::exact::{incircle_sign, orient_sign};
use quillmesh::order::Rng;
use quillmesh::predicates::{incircle, orient2d};

fn sign(x: f64) -> i32 {
    if x > 0.0 {
        1
    } else if x < 0.0 {
        -1
    } else {
        0
    }
}

fn nudge(x: f64, ulps: i64) -> f64 {
    let mut v = x;
    for _ in 0..ulps.unsigned_abs() {
        v = if ulps > 0 { v.next_up() } else { v.next_down() };
    }
    v
}

#[test]
fn orient_matches_exact_on_random_input() {
    let mut r = Rng(1);
    for _ in 0..20000 {
        let v: Vec<f64> = (0..6).map(|_| r.unit() * 2.0 - 1.0).collect();
        let (a, b, c) = (p(v[0], v[1]), p(v[2], v[3]), p(v[4], v[5]));
        assert_eq!(sign(orient2d(a, b, c)), orient_sign(a, b, c));
    }
}

#[test]
fn orient_matches_exact_on_ulp_grid_near_a_line() {
    // Kettner et al.'s experiment: a 64 x 64 grid of 1-ulp steps around (0.5, 0.5),
    // tested against the line through (12, 12) and (24, 24).
    let (q, r) = (p(12.0, 12.0), p(24.0, 24.0));
    let mut zero = 0;
    let mut wrong_naive = 0;
    for i in 0..64 {
        for j in 0..64 {
            let a = p(nudge(0.5, i), nudge(0.5, j));
            let exact = orient_sign(a, q, r);
            assert_eq!(sign(orient2d(a, q, r)), exact, "grid point {i},{j}");
            let naive = (q.x - a.x) * (r.y - a.y) - (q.y - a.y) * (r.x - a.x);
            if sign(naive) != exact {
                wrong_naive += 1;
            }
            zero += (exact == 0) as usize;
        }
    }
    assert_eq!(zero, 64, "only the diagonal is exactly collinear");
    assert!(
        wrong_naive > 100,
        "the test grid should defeat the naive determinant ({wrong_naive})"
    );
}

#[test]
fn orient_on_collinear_points_with_ulp_perturbations() {
    let mut r = Rng(7);
    for _ in 0..5000 {
        let t1 = r.unit();
        let t2 = r.unit() * 1e6;
        let (ax, ay) = (r.unit() * 1e3, r.unit() * 1e3);
        let (dx, dy) = (r.unit() - 0.5, r.unit() - 0.5);
        let a = p(ax, ay);
        let b = p(ax + t1 * dx, ay + t1 * dy);
        let k = r.below(5) as i64 - 2;
        let c = p(nudge(ax + t2 * dx, k), ay + t2 * dy);
        assert_eq!(sign(orient2d(a, b, c)), orient_sign(a, b, c));
        assert_eq!(sign(orient2d(c, a, b)), orient_sign(c, a, b));
    }
}

#[test]
fn incircle_matches_exact_on_random_input() {
    let mut r = Rng(2);
    for _ in 0..5000 {
        let v: Vec<f64> = (0..8).map(|_| r.unit()).collect();
        let (a, b, c, d) = (p(v[0], v[1]), p(v[2], v[3]), p(v[4], v[5]), p(v[6], v[7]));
        assert_eq!(sign(incircle(a, b, c, d)), incircle_sign(a, b, c, d));
    }
}

#[test]
fn incircle_on_cocircular_integer_points_and_ulp_perturbations() {
    // Integer points on the circle of radius 5 are exactly cocircular. Shifted
    // away from zero so 1-ulp nudges stay normal numbers (the predicates, like
    // Shewchuk's, assume no underflow) and the coordinate differences are inexact.
    let ring = [
        (5.0, 0.0),
        (4.0, 3.0),
        (3.0, 4.0),
        (0.0, 5.0),
        (-3.0, 4.0),
        (-4.0, -3.0),
        (0.0, -5.0),
        (3.0, -4.0),
    ]
    .map(|(x, y)| p(x + 100.5, y + 1000.25));
    let mut zeros = 0;
    let mut checked = 0;
    for i in 0..8 {
        for j in i + 1..8 {
            for k in j + 1..8 {
                for l in 0..8 {
                    if l == i || l == j || l == k {
                        continue;
                    }
                    for (dx, dy) in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (3, -2)] {
                        let d = p(nudge(ring[l].x, dx), nudge(ring[l].y, dy));
                        let got = sign(incircle(ring[i], ring[j], ring[k], d));
                        let exact = incircle_sign(ring[i], ring[j], ring[k], d);
                        assert_eq!(got, exact);
                        zeros += (exact == 0) as usize;
                        checked += 1;
                    }
                }
            }
        }
    }
    assert_eq!(zeros, checked / 6, "unperturbed queries are exactly cocircular");
}

#[test]
fn incircle_on_nearly_cocircular_float_points() {
    // Rationally parametrised circle points rounded to doubles: nearly cocircular
    // at a scale where the fast filter cannot decide.
    let mut r = Rng(3);
    for _ in 0..3000 {
        let pts: Vec<_> = (0..4).map(|_| circle_point(r.unit() * 4.0 - 2.0)).collect();
        let s = r.unit() * 1e3;
        let q: Vec<_> = pts.iter().map(|v| p(v.x * s + 7.0, v.y * s - 3.0)).collect();
        assert_eq!(
            sign(incircle(q[0], q[1], q[2], q[3])),
            incircle_sign(q[0], q[1], q[2], q[3])
        );
    }
}
