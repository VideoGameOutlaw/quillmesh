//! Delaunay triangulation: both algorithms, exact properties, brute force.
mod common;
use common::{p, random_points};
use quillmesh::exact::{BigInt, ExactPoints};
use quillmesh::order::Rng;
use quillmesh::{Algorithm, Point, Triangulation, triangulate};

fn both(pts: &[Point]) -> (Triangulation, Triangulation) {
    (
        triangulate(pts, Algorithm::Incremental).unwrap(),
        triangulate(pts, Algorithm::DivideAndConquer).unwrap(),
    )
}

/// Exact checks: orientation, empty circumcircles (against every point),
/// Euler characteristic and area equal to the convex hull's area.
fn check_delaunay(t: &Triangulation) {
    let ex = ExactPoints::new(&t.points);
    let mut area = BigInt::zero();
    for tri in &t.triangles {
        assert_eq!(
            ex.orient(tri[0], tri[1], tri[2]),
            1,
            "{tri:?} not counterclockwise"
        );
        area = area.add(&ex.cross(tri[0], tri[1], tri[2]));
        for v in 0..t.points.len() {
            assert!(
                ex.incircle(tri[0], tri[1], tri[2], v) <= 0,
                "point {v} inside circumcircle of {tri:?}"
            );
        }
    }
    let hull = ex.hull(&t.points);
    assert_eq!(
        area,
        ex.twice_area(&hull),
        "triangles do not cover the convex hull exactly"
    );
    let e = t.edges().len() as i64;
    assert_eq!(
        t.points.len() as i64 - e + t.triangles.len() as i64,
        1,
        "Euler characteristic"
    );
}

/// O(n^4): a triangle is Delaunay iff no point lies strictly inside its circle.
fn brute_force(pts: &[Point]) -> Vec<[usize; 3]> {
    let ex = ExactPoints::new(pts);
    let n = pts.len();
    let mut out = Vec::new();
    for a in 0..n {
        for b in a + 1..n {
            for c in a + 1..n {
                if c == b || ex.orient(a, b, c) != 1 {
                    continue;
                }
                if (0..n).all(|d| ex.incircle(a, b, c, d) <= 0) {
                    out.push([a, b, c]);
                }
            }
        }
    }
    quillmesh::delaunay::canonical(&out)
}

#[test]
fn algorithms_agree_and_are_delaunay_on_random_points() {
    for seed in 0..6 {
        let pts = random_points(150 + 50 * seed as usize, seed);
        let (bw, dc) = both(&pts);
        assert_eq!(bw.canonical(), dc.canonical(), "seed {seed}");
        check_delaunay(&bw);
    }
}

#[test]
fn matches_brute_force_on_small_inputs() {
    for seed in 0..40 {
        let n = 4 + (seed as usize % 17);
        let pts = random_points(n, 100 + seed);
        let (bw, dc) = both(&pts);
        let brute = brute_force(&bw.points);
        assert_eq!(bw.canonical(), brute, "incremental, seed {seed}");
        assert_eq!(dc.canonical(), brute, "divide and conquer, seed {seed}");
    }
}

#[test]
fn large_random_input_agrees() {
    let pts = random_points(20000, 77);
    let (bw, dc) = both(&pts);
    assert_eq!(bw.canonical(), dc.canonical());
    // Every point used, 2n - 2 - h triangles.
    let ex = ExactPoints::new(&bw.points);
    let h = ex.hull(&bw.points).len();
    assert_eq!(bw.triangles.len(), 2 * pts.len() - 2 - h);
}

#[test]
fn cocircular_grid_is_a_valid_delaunay_triangulation() {
    // Every unit square of an integer grid is cocircular: many valid answers;
    // both must be Delaunay, cover the hull and have 2(n-1)^2 triangles.
    let mut pts = Vec::new();
    for i in 0..12 {
        for j in 0..12 {
            pts.push(p(i as f64, j as f64));
        }
    }
    let (bw, dc) = both(&pts);
    check_delaunay(&bw);
    check_delaunay(&dc);
    assert_eq!(bw.triangles.len(), 2 * 11 * 11);
    assert_eq!(dc.triangles.len(), 2 * 11 * 11);
}

#[test]
fn ulp_perturbed_grid() {
    let mut r = Rng(9);
    let mut pts = Vec::new();
    for i in 0..15 {
        for j in 0..15 {
            let mut x = 0.1 * i as f64 + 1.0;
            let mut y = 0.1 * j as f64 + 1.0;
            match r.below(3) {
                0 => x = x.next_up(),
                1 => y = y.next_down(),
                _ => {}
            }
            pts.push(p(x, y));
        }
    }
    let (bw, dc) = both(&pts);
    check_delaunay(&bw);
    check_delaunay(&dc);
}

#[test]
fn duplicates_are_merged() {
    let mut pts = random_points(60, 5);
    let copy = pts.clone();
    pts.extend_from_slice(&copy[..30]);
    pts.push(p(0.0, 0.0));
    pts.push(p(-0.0, 0.0));
    let (bw, dc) = both(&pts);
    assert_eq!(bw.points.len(), 61);
    assert_eq!(bw.input_to_vertex[60], bw.input_to_vertex[0]);
    assert_eq!(bw.input_to_vertex[90], bw.input_to_vertex[91]);
    check_delaunay(&bw);
    assert_eq!(bw.canonical(), dc.canonical());
}

#[test]
fn collinear_input_has_no_triangles() {
    let pts: Vec<Point> = (0..10)
        .map(|i| p(i as f64 * 0.25, 1.0 + i as f64 * 0.75))
        .collect();
    let (bw, dc) = both(&pts);
    assert!(bw.triangles.is_empty() && dc.triangles.is_empty());
    assert_eq!(bw.edges().len(), 9);
    // Collinear points then one off the line: a fan.
    let mut pts = pts;
    pts.push(p(5.0, 0.0));
    let (bw, dc) = both(&pts);
    assert_eq!(bw.triangles.len(), 9);
    assert_eq!(bw.canonical(), dc.canonical());
    check_delaunay(&bw);
}

#[test]
fn collinear_prefix_then_points_on_both_sides() {
    // Insertion order matters for the incremental algorithm's start-up.
    let mut pts: Vec<Point> = (0..6).map(|i| p(i as f64, 0.0)).collect();
    pts.extend_from_slice(&[p(2.5, 1.0), p(2.5, -1.3), p(7.0, 0.0), p(-1.0, 0.0)]);
    let (bw, dc) = both(&pts);
    check_delaunay(&bw);
    check_delaunay(&dc);
}

#[test]
fn rejects_non_finite_points() {
    let pts = [p(0.0, 0.0), p(f64::NAN, 1.0)];
    assert_eq!(
        triangulate(&pts, Algorithm::Incremental).unwrap_err(),
        quillmesh::Error::NonFinite(1)
    );
}

#[test]
fn bowyer_watson_cavity_is_the_conflict_set() {
    let pts = random_points(40, 11);
    for k in [3, 10, 25, 39] {
        let (tris, cav) = quillmesh::delaunay::bowyer_watson_step(&pts, k).unwrap();
        let q = pts[k];
        for (i, t) in tris.iter().enumerate() {
            let inside = quillmesh::exact::incircle_sign(pts[t[0]], pts[t[1]], pts[t[2]], q) > 0;
            assert_eq!(cav.contains(&i), inside, "step {k}, triangle {i}");
        }
    }
}
