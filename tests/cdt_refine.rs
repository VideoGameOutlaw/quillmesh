//! Constrained Delaunay triangulation and Delaunay refinement on a PSLG suite.
mod common;
use common::{add_loop, check_mesh, check_segments_present, float_area, p, suite};
use quillmesh::cdt::triangulate_pslg;
use quillmesh::exact::{BigInt, ExactPoints};
use quillmesh::refine::{encroaches, refine};
use quillmesh::{Error, Pslg, RefineOptions};

/// A Steiner budget far above what any suite shape needs, so a broken build
/// fails quickly instead of refining forever.
fn opts(min_angle: f64) -> RefineOptions {
    RefineOptions {
        min_angle,
        max_area: None,
        max_steiner: 20_000,
    }
}

fn exact_domain_area(g: &Pslg, loops_sign: &[(Vec<usize>, i32)]) -> BigInt {
    let ex = ExactPoints::new(&g.points);
    let mut s = BigInt::zero();
    for (l, sign) in loops_sign {
        let a = ex.twice_area(l);
        s = if *sign > 0 { s.add(&a) } else { s.sub(&a) };
    }
    s
}

#[test]
fn cdt_of_suite_is_valid_and_exact() {
    for shape in suite() {
        let m = triangulate_pslg(&shape.pslg).unwrap();
        // No Steiner points: the mesh points are the input points, so the
        // area check is exact against the polygon areas.
        assert_eq!(m.points.len(), shape.pslg.points.len(), "{}", shape.name);
        let twice = check_mesh(&m, shape.holes);
        let got = float_area(&m);
        assert!(
            (got - shape.area).abs() <= 1e-9 * shape.area,
            "{}: area {got} vs {}",
            shape.name,
            shape.area
        );
        assert!(twice.signum() > 0);
        check_segments_present(&m, &shape.pslg, |i| i);
    }
}

#[test]
fn square_with_hole_area_is_exact() {
    let mut g = Pslg::default();
    let outer = add_loop(&mut g, &[p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)]);
    let inner = add_loop(&mut g, &[p(0.3, 0.3), p(0.7, 0.3), p(0.7, 0.6), p(0.3, 0.6)]);
    g.points.push(p(0.1, 0.8)); // a free vertex inside the domain
    g.holes.push(p(0.5, 0.5));
    let m = triangulate_pslg(&g).unwrap();
    let twice = check_mesh(&m, 1);
    let want = exact_domain_area(&g, &[(outer, 1), (inner, -1)]);
    assert_eq!(twice, want);
}

#[test]
fn crossing_segments_are_rejected() {
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)]);
    g.points
        .extend_from_slice(&[p(1.0, 1.0), p(3.0, 3.0), p(1.0, 3.0), p(3.0, 1.0)]);
    g.segments.push([4, 5]);
    g.segments.push([6, 7]);
    let err = triangulate_pslg(&g).unwrap_err();
    assert_eq!(err, Error::SegmentsCross(5, 4));
    assert!(err.to_string().contains("crosses"));
}

#[test]
fn segment_through_a_vertex_is_split_there() {
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)]);
    g.points
        .extend_from_slice(&[p(1.0, 1.0), p(2.0, 2.0), p(3.0, 3.0), p(2.0, 3.5)]);
    g.segments.push([4, 6]);
    let m = triangulate_pslg(&g).unwrap();
    check_mesh(&m, 0);
    check_segments_present(&m, &g, |i| i);
    assert!(m.subsegments.iter().any(|(e, s)| *e == [4, 5] && *s == Some(4)));
}

#[test]
fn many_random_segments_without_crossings() {
    // A fan of non-crossing segments from a centre to random points.
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(-0.1, -0.1), p(1.1, -0.1), p(1.1, 1.1), p(-0.1, 1.1)]);
    g.points.push(p(0.5, 0.5));
    let pts = common::random_points(200, 21);
    for (i, q) in pts.iter().enumerate() {
        g.points.push(*q);
        if i % 4 == 0 {
            g.segments.push([4, i + 5]);
        }
    }
    let m = triangulate_pslg(&g);
    match m {
        Ok(m) => {
            check_mesh(&m, 0);
            check_segments_present(&m, &g, |i| i);
        }
        Err(e) => panic!("{e}"),
    }
}

fn check_refined(
    name: &str,
    m: &quillmesh::TriMesh,
    s: &quillmesh::RefineStats,
    g: &Pslg,
    area: f64,
    holes: usize,
    bound: f64,
) {
    assert!(!s.hit_limit, "{name}: did not terminate");
    check_mesh(m, holes);
    check_segments_present(m, g, |i| i);
    let got = float_area(m);
    assert!((got - area).abs() <= 1e-9 * area, "{name}: area {got} vs {area}");
    assert!(
        s.min_angle_non_exempt >= bound - 1e-9,
        "{name}: min angle {} < {bound}",
        s.min_angle_non_exempt
    );
    assert_eq!(s.triangles, m.triangles.len());
}

#[test]
fn refinement_achieves_the_default_bound_on_the_suite() {
    for shape in suite() {
        let (m, s) = refine(&shape.pslg, opts(20.7)).unwrap();
        check_refined(shape.name, &m, &s, &shape.pslg, shape.area, shape.holes, 20.7);
        if !shape.small_angles {
            assert_eq!(s.exempt_triangles, 0, "{}", shape.name);
            assert!(s.min_angle >= 20.7 - 1e-9, "{}: {}", shape.name, s.min_angle);
        } else {
            // The input angle itself is 5 degrees and must survive.
            assert!(s.min_angle < 5.01, "{}", shape.name);
        }
    }
}

#[test]
fn refinement_to_thirty_degrees() {
    for shape in suite().into_iter().filter(|s| !s.small_angles) {
        let (m, s) = refine(&shape.pslg, opts(30.0)).unwrap();
        check_refined(shape.name, &m, &s, &shape.pslg, shape.area, shape.holes, 30.0);
    }
}

#[test]
fn maximum_area_constraint() {
    let shape = &suite()[2]; // lake
    let max = 0.5;
    let (m, s) = refine(
        &shape.pslg,
        RefineOptions {
            max_area: Some(max),
            ..opts(20.7)
        },
    )
    .unwrap();
    check_refined(shape.name, &m, &s, &shape.pslg, shape.area, shape.holes, 20.7);
    for t in &m.triangles {
        let a = common::polygon_area(&[m.points[t[0]], m.points[t[1]], m.points[t[2]]]);
        assert!(a <= max, "triangle area {a}");
    }
    assert!(m.triangles.len() as f64 >= shape.area / max);
}

#[test]
fn right_angle_on_a_diametral_circle_does_not_encroach() {
    // The apex of a right isosceles triangle lies exactly on the diametral
    // circle of the hypotenuse: not encroaching (open circle), so the triangle
    // (angles 45, 45, 90) is left as it is.
    let mut g = Pslg::default();
    add_loop(&mut g, &[p(0.0, 0.0), p(2.0, 0.0), p(1.0, 1.0)]);
    let (m, s) = refine(&g, opts(20.7)).unwrap();
    assert_eq!(m.triangles.len(), 1);
    assert_eq!(s.steiner_points, 0);
    assert!(!encroaches(p(1.0, 1.0), p(0.0, 0.0), p(2.0, 0.0)));
    assert!(encroaches(p(1.0, 0.999), p(0.0, 0.0), p(2.0, 0.0)));
}

#[test]
fn point_set_refinement_uses_the_hull_as_boundary() {
    let pts = common::random_points(100, 4);
    let g = Pslg {
        points: pts.clone(),
        ..Default::default()
    };
    let (m, s) = refine(&g, opts(20.7)).unwrap();
    assert!(!s.hit_limit);
    check_mesh(&m, 0);
    assert!(s.min_angle >= 20.7 - 1e-9);
    let ex = ExactPoints::new(&pts);
    let hull = ex.hull(&pts);
    let hull_area = common::polygon_area(&hull.iter().map(|&i| pts[i]).collect::<Vec<_>>());
    assert!((float_area(&m) - hull_area).abs() < 1e-9 * hull_area);
}
