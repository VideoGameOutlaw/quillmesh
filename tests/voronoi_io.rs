//! Voronoi cells as the Delaunay dual, and file formats.
mod common;
use common::{p, random_points};
use quillmesh::io::{parse_node, parse_poly, write_ele, write_node, write_poly};
use quillmesh::voronoi::{BBox, cells, circumcenter, polygon_area};
use quillmesh::{Algorithm, triangulate};

fn inside_convex(poly: &[quillmesh::Point], q: quillmesh::Point, tol: f64) -> bool {
    (0..poly.len()).all(|i| {
        let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
        (b.x - a.x) * (q.y - a.y) - (b.y - a.y) * (q.x - a.x) >= -tol
    })
}

#[test]
fn cells_tile_the_box_and_contain_their_nearest_points() {
    let pts = random_points(300, 8);
    let t = triangulate(&pts, Algorithm::Incremental).unwrap();
    let bb = BBox {
        min: p(-0.5, -0.5),
        max: p(1.5, 1.5),
    };
    let c = cells(&t, bb);
    let total: f64 = c.iter().map(|cell| polygon_area(cell)).sum();
    assert!((total - 4.0).abs() < 1e-9, "cells cover the box: {total}");
    for (i, cell) in c.iter().enumerate() {
        assert!(inside_convex(cell, t.points[i], 0.0), "site {i} inside its cell");
    }
    let qs = random_points(2000, 9);
    for q in qs {
        let near = (0..t.points.len())
            .min_by(|&a, &b| {
                let da = (t.points[a].x - q.x).powi(2) + (t.points[a].y - q.y).powi(2);
                let db = (t.points[b].x - q.x).powi(2) + (t.points[b].y - q.y).powi(2);
                da.total_cmp(&db)
            })
            .unwrap();
        assert!(
            inside_convex(&c[near], q, 1e-12),
            "query point in its nearest site's cell"
        );
    }
}

#[test]
fn circumcenters_are_cell_corners() {
    let pts = random_points(120, 10);
    let t = triangulate(&pts, Algorithm::DivideAndConquer).unwrap();
    let bb = BBox {
        min: p(-3.0, -3.0),
        max: p(4.0, 4.0),
    };
    let c = cells(&t, bb);
    let mut checked = 0;
    for tri in &t.triangles {
        let cc = circumcenter(t.points[tri[0]], t.points[tri[1]], t.points[tri[2]]);
        if cc.x.abs() > 2.5 || cc.y.abs() > 2.5 {
            continue;
        }
        for &v in tri {
            let d = c[v]
                .iter()
                .map(|q| (q.x - cc.x).hypot(q.y - cc.y))
                .fold(f64::MAX, f64::min);
            assert!(d < 1e-9, "circumcenter missing from cell {v}: {d}");
        }
        checked += 1;
    }
    assert!(checked > 150);
}

#[test]
fn collinear_sites_give_strips() {
    let pts: Vec<_> = (0..5).map(|i| p(i as f64, 0.0)).collect();
    let t = triangulate(&pts, Algorithm::Incremental).unwrap();
    let c = cells(
        &t,
        BBox {
            min: p(-1.0, -1.0),
            max: p(5.0, 1.0),
        },
    );
    let areas: Vec<f64> = c.iter().map(|x| polygon_area(x)).collect();
    assert_eq!(areas, vec![3.0, 2.0, 2.0, 2.0, 3.0]);
}

#[test]
fn node_and_ele_round_trip() {
    let pts = random_points(50, 12);
    let (back, base) = parse_node(&write_node(&pts)).unwrap();
    assert_eq!(base, 1);
    assert_eq!(back, pts);
    let t = triangulate(&pts, Algorithm::Incremental).unwrap();
    let ele = write_ele(&t.triangles);
    assert_eq!(ele.lines().count(), t.triangles.len() + 1);
    let shape = &common::suite()[1];
    let m = quillmesh::cdt::triangulate_pslg(&shape.pslg).unwrap();
    let g = parse_poly(&write_poly(&m), None).unwrap();
    assert_eq!(g.points, m.points);
    assert_eq!(g.segments.len(), m.subsegments.len());
}
