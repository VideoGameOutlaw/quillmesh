//! Regression tests for bugs found in review, plus randomised PSLG properties.
mod common;
use common::{add_loop, check_mesh, check_mesh_any, check_segments_present, p};
use quillmesh::cdt::triangulate_pslg;
use quillmesh::delaunay::canonical;
use quillmesh::detmath::cos_deg;
use quillmesh::exact::ExactPoints;
use quillmesh::io::parse_poly;
use quillmesh::order::Rng;
use quillmesh::refine::refine;
use quillmesh::voronoi::{BBox, cells, polygon_area};
use quillmesh::{Algorithm, Error, Point, Pslg, RefineOptions, TriMesh, triangulate};

fn opts(min_angle: f64) -> RefineOptions {
    RefineOptions {
        min_angle,
        max_area: None,
        max_steiner: 50_000,
    }
}

/// Every triangle counterclockwise and its circumcircle empty of every point.
fn assert_delaunay(t: &quillmesh::Triangulation) {
    let ex = ExactPoints::new(&t.points);
    assert!(!t.triangles.is_empty());
    for tr in &t.triangles {
        assert_eq!(ex.orient(tr[0], tr[1], tr[2]), 1);
        for v in 0..t.points.len() {
            assert!(ex.incircle(tr[0], tr[1], tr[2], v) <= 0, "{tr:?} contains {v}");
        }
    }
}

#[test]
fn tiny_huge_and_subnormal_coordinates_are_scaled_exactly() {
    // Before the fix, 1e-300 gave no triangles at all (every product underflowed
    // to zero, so every point looked collinear) and 1e300 panicked in point
    // location (products overflowed to infinity).
    let base: Vec<Point> = common::random_points(150, 3)
        .into_iter()
        // No zero coordinates: ExactPoints would shift everything to 2^-1074.
        .chain((1..7).flat_map(|i| (1..7).map(move |j| p(i as f64, j as f64))))
        .collect();
    let reference = triangulate(&base, Algorithm::Incremental).unwrap().canonical();
    for s in [
        2f64.powi(-1000),
        2f64.powi(1000),
        1e-300,
        1e300,
        1e-310,
        1e-160,
        1e160,
    ] {
        let pts: Vec<Point> = base.iter().map(|q| p(q.x * s, q.y * s)).collect();
        for algo in [Algorithm::Incremental, Algorithm::DivideAndConquer] {
            let t = triangulate(&pts, algo).unwrap();
            assert_delaunay(&t);
            assert_eq!(t.points, pts, "points come back bit for bit");
            // A power-of-two scale is exact, so the triangles are the same
            // (the grid is cocircular: compare one algorithm with itself).
            if algo == Algorithm::Incremental && s.log2().fract() == 0.0 {
                assert_eq!(t.canonical(), reference, "scale {s}");
            }
        }
    }
}

#[test]
fn tiny_pslg_refines_like_the_unscaled_one() {
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(0.0, 0.0), p(3.0, 0.0), p(3.0, 2.0), p(0.0, 2.0)]);
    add_loop(&mut g, &[p(1.0, 0.5), p(2.0, 0.5), p(1.5, 1.5)]);
    g.holes.push(p(1.5, 0.8));
    let o = RefineOptions {
        max_area: Some(0.05),
        ..opts(25.0)
    };
    let (m1, s1) = refine(&g, o).unwrap();
    let k = 2f64.powi(-500);
    let mut tiny = g.clone();
    tiny.points.iter_mut().for_each(|q| *q = p(q.x * k, q.y * k));
    tiny.holes.iter_mut().for_each(|q| *q = p(q.x * k, q.y * k));
    let o = RefineOptions {
        max_area: Some(0.05 * k * k),
        ..o
    };
    let (m2, s2) = refine(&tiny, o).unwrap();
    assert!(s1.steiner_points > 20, "{}", s1.steiner_points);
    assert_eq!(m1.triangles, m2.triangles);
    assert_eq!(s1.steiner_points, s2.steiner_points);
    for (a, b) in m1.points.iter().zip(&m2.points) {
        assert_eq!((a.x * k, a.y * k), (b.x, b.y));
    }
    check_mesh(&m2, 1);
}

#[test]
fn wide_but_feasible_range_is_scaled_up_and_exact() {
    // Detail at 1e-90 next to coordinates of 1: products of differences
    // underflow unless the input is scaled up first.
    let e = 1e-90;
    let pts = [
        p(0.0, 0.0),
        p(1.0, 0.0),
        p(0.0, 1.0),
        p(e, e),
        p(2.0 * e, 0.0),
        p(0.0, 2.0 * e),
        p(e, 3.0 * e),
    ];
    for algo in [Algorithm::Incremental, Algorithm::DivideAndConquer] {
        let t = triangulate(&pts, algo).unwrap();
        assert_delaunay(&t);
        assert_eq!(t.triangles.len(), 7); // 2n - 2 - h with 5 hull vertices
        assert_eq!(t.points, pts);
    }
}

#[test]
fn coordinate_range_too_wide_is_rejected() {
    let pts = [p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), p(1e-200, 1e-200)];
    assert_eq!(
        triangulate(&pts, Algorithm::Incremental).unwrap_err(),
        Error::CoordinateRange
    );
    let g = Pslg {
        points: pts.to_vec(),
        segments: vec![[0, 1]],
        ..Default::default()
    };
    assert_eq!(triangulate_pslg(&g).unwrap_err(), Error::CoordinateRange);
}

#[test]
fn non_finite_hole_is_rejected() {
    // A NaN hole seed used to make the point location stop anywhere and
    // remove the whole domain (zero triangles, no error).
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)]);
    g.holes.push(p(1.0, 1.0));
    g.holes.push(p(f64::NAN, 1.0));
    assert_eq!(triangulate_pslg(&g).unwrap_err(), Error::NonFiniteHole(1));
    g.holes[1] = p(1.0, f64::INFINITY);
    assert_eq!(refine(&g, opts(20.0)).unwrap_err(), Error::NonFiniteHole(1));
}

#[test]
fn hole_seeds_outside_the_domain_or_inside_a_hole_change_nothing() {
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)]);
    add_loop(&mut g, &[p(1.0, 1.0), p(3.0, 1.0), p(3.0, 3.0), p(1.0, 3.0)]);
    g.points.push(p(9.0, 9.0)); // a free vertex outside the square
    g.holes.push(p(2.0, 2.0));
    let base = triangulate_pslg(&g).unwrap();
    check_mesh(&base, 1);
    assert_eq!(base.triangles.len(), 8);
    let mut more = g.clone();
    more.holes
        .extend_from_slice(&[p(2.5, 2.5), p(20.0, 20.0), p(-5.0, 1.0), p(6.0, 6.0)]);
    let m = triangulate_pslg(&more).unwrap();
    assert_eq!(canonical(&m.triangles), canonical(&base.triangles));
}

#[test]
fn bad_refine_options_are_rejected() {
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0)]);
    for q in [f64::NAN, -1.0, 60.0, 75.0, f64::INFINITY] {
        assert!(
            matches!(refine(&g, opts(q)), Err(Error::BadOption(_))),
            "angle {q}"
        );
    }
    for a in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let o = RefineOptions {
            max_area: Some(a),
            ..opts(20.0)
        };
        assert!(matches!(refine(&g, o), Err(Error::BadOption(_))), "area {a}");
    }
}

#[test]
fn hull_sliver_point_set_refinement_terminates() {
    // Three points with a 2.86 degree hull angle and no segments. Hull edges
    // were all one pseudo-segment, so the small-angle exemption never applied:
    // splits cascaded into the corner down to 1e-77, where the predicates
    // underflowed and the mesh stopped being Delaunay, until the Steiner limit.
    let g = Pslg {
        points: vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 0.05)],
        ..Default::default()
    };
    let (m, s) = refine(&g, opts(20.7)).unwrap();
    assert!(!s.hit_limit);
    assert!(s.steiner_points < 500, "{} Steiner points", s.steiner_points);
    assert!(
        s.min_angle_non_exempt >= 20.7 - 1e-9,
        "{}",
        s.min_angle_non_exempt
    );
    check_mesh(&m, 0);
    let area: f64 = common::float_area(&m);
    assert!((area - 0.025).abs() < 1e-15);
}

fn fan(lengths: impl Fn(usize) -> f64) -> Pslg {
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(-2.0, -2.0), p(2.0, -2.0), p(2.0, 2.0), p(-2.0, 2.0)]);
    g.points.push(p(0.0, 0.0));
    for k in 0..12 {
        // 3 degrees apart (the crate's own cosine series, no libm).
        let deg = 10.0 + 3.0 * k as f64;
        let u = p(cos_deg(deg), cos_deg(90.0 - deg));
        let r = lengths(k);
        g.points.push(p(r * u.x, r * u.y));
        g.segments.push([4, 5 + k]);
    }
    g
}

#[test]
fn fan_of_twelve_segments_three_degrees_apart_terminates() {
    for (name, g) in [
        ("equal", fan(|_| 1.5)),
        ("growing", fan(|k| 0.3 + 0.1 * k as f64)),
    ] {
        for q in [20.7, 30.0] {
            let (m, s) = refine(&g, opts(q)).unwrap();
            assert!(!s.hit_limit, "{name} q{q}");
            assert!(s.steiner_points < 5000, "{name} q{q}: {}", s.steiner_points);
            assert!(
                s.min_angle_non_exempt >= q - 1e-9,
                "{name} q{q}: {}",
                s.min_angle_non_exempt
            );
            assert!(s.exempt_triangles > 0);
            check_mesh(&m, 0);
            check_segments_present(&m, &g, |i| i);
        }
    }
}

/// Every vertex of every subsegment lies exactly (exact orient2d) on the input
/// segment it belongs to.
fn assert_subsegments_on_parents(m: &TriMesh, g: &Pslg) {
    let mut all = m.points.clone();
    all.extend_from_slice(&g.points);
    let ex = ExactPoints::new(&all);
    let n = m.points.len();
    for (e, s) in &m.subsegments {
        let Some(s) = s else { continue };
        let [a, b] = g.segments[*s];
        for &v in e {
            assert_eq!(ex.orient(n + a, n + b, v), 0, "vertex {v} is off segment {s}");
        }
    }
}

#[test]
fn split_points_lie_exactly_on_slanted_segments() {
    // Concentric-shell split points were placed at an irrational fraction of
    // the subsegment, so they sat a rounding error off slanted segments.
    let mut g = Pslg::default();
    add_loop(
        &mut g,
        &[p(0.0, 0.0), p(7.0, 1.0), p(9.0, 6.0), p(2.0, 8.0), p(-3.0, 4.0)],
    );
    g.points
        .extend_from_slice(&[p(1.0, 2.0), p(6.0, 5.0), p(3.0, 1.0)]);
    g.segments.push([5, 6]);
    g.segments.push([5, 7]);
    for q in [20.7, 30.0] {
        let o = RefineOptions {
            max_area: Some(0.2),
            ..opts(q)
        };
        let (m, s) = refine(&g, o).unwrap();
        assert!(!s.hit_limit);
        assert!(s.segment_splits > 50);
        assert_eq!(s.inexact_splits, 0);
        check_mesh(&m, 0);
        check_segments_present(&m, &g, |i| i);
        assert_subsegments_on_parents(&m, &g);
    }
}

#[test]
fn voronoi_cells_far_from_the_origin() {
    // The bisector test n.x <= (|o|^2 - |s|^2)/2 cancelled catastrophically:
    // at 1e8 the cells of 50 sites in a unit square covered 14 square units.
    for (off, scale) in [(1e8, 1.0), (0.0, 1e-300), (0.0, 1e300), (-3e12, 1.0)] {
        let pts: Vec<Point> = common::random_points(50, 3)
            .into_iter()
            .map(|q| p(off + q.x * scale, off + q.y * scale))
            .collect();
        let t = triangulate(&pts, Algorithm::Incremental).unwrap();
        let bb = BBox::around(&t.points, 0.1);
        let c = cells(&t, bb);
        // Areas in box-relative units: the shoelace formula itself cancels
        // badly far from the origin, and overflows or underflows at 1e+-300.
        let (w, h) = (bb.max.x - bb.min.x, bb.max.y - bb.min.y);
        let unit = |q: &Point| p((q.x - bb.min.x) / w, (q.y - bb.min.y) / h);
        let total: f64 = c
            .iter()
            .map(|c| polygon_area(&c.iter().map(unit).collect::<Vec<_>>()))
            .sum();
        let want = 1.0;
        // The sites themselves are only known to an ulp of the offset.
        let tol = 1e-9 + 4.0 * off.abs() * f64::EPSILON;
        assert!(
            (total - want).abs() <= tol,
            "offset {off} scale {scale}: {total} vs {want}"
        );
        for (i, cell) in c.iter().enumerate() {
            assert!(cell.len() >= 3, "cell {i} is empty");
            let s = unit(&t.points[i]);
            let inside = (0..cell.len()).all(|k| {
                let (a, b) = (unit(&cell[k]), unit(&cell[(k + 1) % cell.len()]));
                (b.x - a.x) * (s.y - a.y) - (b.y - a.y) * (s.x - a.x) >= -1e-12
            });
            assert!(inside, "offset {off} scale {scale}: site {i} outside its cell");
        }
    }
}

#[test]
fn absurd_vertex_count_is_a_parse_error() {
    // The header count used to size an allocation directly.
    let text = "100000000000000 2 0 0\n1 0 0\n2 1 0\n";
    assert!(matches!(parse_poly(text, None), Err(Error::Parse { .. })));
}

#[test]
fn poly_with_attributes_markers_comments_and_regions() {
    let text = "# header\n\
                4 2 1 1  # one attribute, markers\n\
                1 0 0 7.5 1\n2 4 0 7.5 1\n3 4 4 7.5 1\n4 0 4 7.5 1\n\
                \n\
                4 1\n1 1 2 5\n2 2 3 5\n3 3 4 5\n4 4 1 5\n\
                0\n\
                1\n1 2 2 3 0.5  # one region: ignored\n";
    let g = parse_poly(text, None).unwrap();
    assert_eq!(g.points[2], p(4.0, 4.0));
    assert_eq!(g.segments, vec![[0, 1], [1, 2], [2, 3], [3, 0]]);
    assert!(g.holes.is_empty());
    let zero_based = "3 2 0 0\n0 0 0\n1 1 0\n2 0 1\n3 0\n0 0 1\n1 1 2\n2 2 0\n";
    let g = parse_poly(zero_based, None).unwrap();
    assert_eq!(g.segments, vec![[0, 1], [1, 2], [2, 0]]);
    let bad = "3 2 0 0\n1 0 0\n2 1 0\n3 0 1\n1 0\n1 0 4\n";
    assert!(matches!(parse_poly(bad, None), Err(Error::Parse { line: 6, .. })));
}

#[test]
fn overlapping_collinear_segments_and_dangling_segments() {
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(0.0, 0.0), p(6.0, 0.0), p(6.0, 4.0), p(0.0, 4.0)]);
    // 4..8 on the line y = 2; segments 4-6 and 5-8 overlap between 5 and 6.
    g.points
        .extend_from_slice(&[p(1.0, 2.0), p(2.0, 2.0), p(3.0, 2.0), p(4.0, 2.0), p(5.0, 2.0)]);
    g.segments.push([4, 6]);
    g.segments.push([5, 8]);
    // A dangling segment inside, and one from a corner out into the exterior.
    g.points
        .extend_from_slice(&[p(1.0, 3.0), p(2.5, 3.5), p(7.0, 5.0)]);
    g.segments.push([9, 10]);
    g.segments.push([11, 2]);
    let m = triangulate_pslg(&g).unwrap();
    check_mesh(&m, 0);
    // Every piece of the union 4..8 is constrained; the overlap carries the
    // lower segment index.
    for (a, b, s) in [(4, 5, 4), (5, 6, 4), (6, 7, 5), (7, 8, 5), (9, 10, 6), (2, 11, 7)] {
        assert!(
            m.subsegments.iter().any(|(e, l)| *e == [a, b] && *l == Some(s)),
            "{a}-{b}"
        );
    }
    let (r, s) = refine(&g, opts(25.0)).unwrap();
    assert!(!s.hit_limit);
    assert!(s.min_angle_non_exempt >= 25.0 - 1e-9);
    check_mesh(&r, 0);
}

/// Random PSLG: integer points (with a duplicate and points on segments), a
/// random subset of the edges of their Delaunay triangulation as segments (so
/// none cross), random hole seeds.
fn random_pslg(seed: u64) -> Pslg {
    let mut r = Rng(seed);
    let n = 8 + r.below(40);
    let mut points: Vec<Point> = (0..n)
        .map(|_| {
            let x = r.below(64) as f64;
            let y = r.below(64) as f64;
            p(x, y)
        })
        .collect();
    let dup = points[r.below(n)];
    points.push(dup);
    let t = triangulate(&points, Algorithm::Incremental).unwrap();
    let mut segments = Vec::new();
    for e in t.edges() {
        if r.below(3) == 0 {
            // Refer to the input index of each distinct vertex (the last
            // occurrence for one end, so the duplicate gets used too).
            let a = t.input_to_vertex.iter().rposition(|&v| v == e[0]).unwrap();
            let b = t.input_to_vertex.iter().position(|&v| v == e[1]).unwrap();
            segments.push([a, b]);
        }
    }
    let holes = (0..r.below(3))
        .map(|_| {
            let x = r.unit() * 64.0;
            let y = r.unit() * 64.0;
            p(x, y)
        })
        .collect();
    Pslg {
        points,
        segments,
        holes,
        keep_convex_hull: r.below(4) == 0,
    }
}

#[test]
fn random_pslgs_give_exact_constrained_meshes_and_refine() {
    let mut refined = 0;
    for seed in 0..60 {
        let g = random_pslg(seed);
        // With keep_convex_hull the hull edges bound the CDT without being
        // segments, which check_mesh rejects; refinement makes them segments.
        let m = triangulate_pslg(&Pslg {
            keep_convex_hull: false,
            ..g.clone()
        })
        .unwrap();
        let (_, e1) = check_mesh_any(&m);
        let (r, s) = refine(
            &g,
            RefineOptions {
                min_angle: 25.0,
                max_area: Some(20.0),
                max_steiner: 50_000,
            },
        )
        .unwrap();
        assert!(!s.hit_limit, "seed {seed}");
        assert_eq!(s.skipped, 0, "seed {seed}");
        assert_eq!(s.inexact_splits, 0, "seed {seed}");
        assert!(
            r.triangles.is_empty() || s.min_angle_non_exempt >= 25.0 - 1e-9,
            "seed {seed}: {}",
            s.min_angle_non_exempt
        );
        let (_, e2) = check_mesh_any(&r);
        if !g.keep_convex_hull {
            assert_eq!(e1, e2, "seed {seed}: refinement changed the topology");
        }
        for t in &r.triangles {
            let a = common::polygon_area(&[r.points[t[0]], r.points[t[1]], r.points[t[2]]]);
            assert!(a <= 20.0, "seed {seed}: area {a}");
        }
        if !m.triangles.is_empty() && !g.keep_convex_hull {
            refined += 1;
            let (a, b) = (common::float_area(&r), common::float_area(&m));
            assert!((a - b).abs() < 1e-9 * b, "seed {seed}: area {a} vs {b}");
        }
        assert_subsegments_on_parents(&r, &g);
    }
    assert!(refined > 30, "{refined}");
}
