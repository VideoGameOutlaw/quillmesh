//! Throughput of both Delaunay algorithms and refinement time on the test suite.
//! Usage: bench [number of points, default 1000000]
#[path = "../../tests/common/mod.rs"]
mod common;

use quillmesh::{Algorithm, RefineOptions, refine, triangulate};
use std::time::Instant;

fn main() {
    let n: usize = std::env::args()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .unwrap_or(1_000_000);
    let pts = common::random_points(n, 2026);
    for algo in [Algorithm::Incremental, Algorithm::DivideAndConquer] {
        let mut best = f64::MAX;
        let mut tris = 0;
        for _ in 0..3 {
            let t0 = Instant::now();
            let t = triangulate(&pts, algo).unwrap();
            best = best.min(t0.elapsed().as_secs_f64());
            tris = t.triangles.len();
        }
        println!(
            "{algo:?}: {n} points, {tris} triangles, best of 3 {:.3} s, {:.2} M points/s",
            best,
            n as f64 / best / 1e6
        );
    }
    for q in [20.7, 30.0] {
        for shape in common::suite() {
            if q > 21.0 && shape.small_angles {
                continue;
            }
            let opts = RefineOptions {
                min_angle: q,
                ..Default::default()
            };
            let t0 = Instant::now();
            let (_, s) = refine::refine(&shape.pslg, opts).unwrap();
            let ms = t0.elapsed().as_secs_f64() * 1e3;
            println!(
                "refine -q{q} {:18} {:6} triangles {:5} Steiner  min angle {:6.2} (non-exempt {:6.2})  {ms:7.2} ms",
                shape.name, s.triangles, s.steiner_points, s.min_angle, s.min_angle_non_exempt
            );
        }
    }
    let shape = &common::suite()[2];
    let opts = RefineOptions {
        max_area: Some(0.0005),
        ..Default::default()
    };
    let t0 = Instant::now();
    let (_, s) = refine::refine(&shape.pslg, opts).unwrap();
    let secs = t0.elapsed().as_secs_f64();
    println!(
        "refine lake -a0.0005: {} triangles in {:.3} s ({:.0} k triangles/s), min angle {:.2}",
        s.triangles,
        secs,
        s.triangles as f64 / secs / 1e3,
        s.min_angle
    );
}
