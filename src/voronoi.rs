//! Voronoi diagram as the dual of the Delaunay triangulation, clipped to a box.
//!
//! The Voronoi cell of a site is the intersection of the half-planes closer to
//! it than to each other site; only Delaunay neighbours contribute bounding
//! half-planes, so each cell is the box clipped by the bisectors of the site's
//! Delaunay edges. Cell corners away from the box are the circumcenters of the
//! Delaunay triangles around the site.

use crate::Point;
use crate::delaunay::Triangulation;

#[derive(Clone, Copy, Debug)]
pub struct BBox {
    pub min: Point,
    pub max: Point,
}

impl BBox {
    /// Bounding box of the points, grown by `margin` times its larger side.
    pub fn around(pts: &[Point], margin: f64) -> BBox {
        let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
        for p in pts {
            x0 = x0.min(p.x);
            y0 = y0.min(p.y);
            x1 = x1.max(p.x);
            y1 = y1.max(p.y);
        }
        // The margin is relative to the extent (an absolute floor would dwarf
        // tiny inputs: at 1e-300 most cells collapsed to nothing).
        let span = (x1 - x0).max(y1 - y0);
        let span = if span > 0.0 {
            span
        } else {
            x0.abs().max(y0.abs()).max(1.0)
        };
        let m = margin * span;
        BBox {
            min: Point::new(x0 - m, y0 - m),
            max: Point::new(x1 + m, y1 + m),
        }
    }
}

/// Clips a convex polygon to the half-plane `n . (x - m) <= 0`.
fn clip(poly: &[Point], nx: f64, ny: f64, m: Point) -> Vec<Point> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for i in 0..poly.len() {
        let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
        // Measured from the bisector's midpoint, not from the origin: with
        // `n . x <= c` the products cancel catastrophically for sites far from
        // the origin (at 1e8 the cells were off by whole units).
        let fp = nx * (p.x - m.x) + ny * (p.y - m.y);
        let fq = nx * (q.x - m.x) + ny * (q.y - m.y);
        if fp <= 0.0 {
            out.push(p);
        }
        if (fp < 0.0 && fq > 0.0) || (fp > 0.0 && fq < 0.0) {
            let t = fp / (fp - fq);
            out.push(Point::new(p.x + (q.x - p.x) * t, p.y + (q.y - p.y) * t));
        }
    }
    out
}

/// Voronoi cells (counterclockwise polygons), one per distinct site of `tri`,
/// clipped to `bbox`. A site outside the box gets an empty cell.
pub fn cells(tri: &Triangulation, bbox: BBox) -> Vec<Vec<Point>> {
    let n = tri.points.len();
    let mut nbrs: Vec<Vec<usize>> = vec![Vec::new(); n];
    for [a, b] in tri.edges() {
        nbrs[a].push(b);
        nbrs[b].push(a);
    }
    let boxpoly = vec![
        bbox.min,
        Point::new(bbox.max.x, bbox.min.y),
        bbox.max,
        Point::new(bbox.min.x, bbox.max.y),
    ];
    (0..n)
        .map(|i| {
            let s = tri.points[i];
            let mut poly = boxpoly.clone();
            for &j in &nbrs[i] {
                let o = tri.points[j];
                // |x - s|^2 <= |x - o|^2  <=>  (o - s) . (x - (s + o) / 2) <= 0.
                // The normal is divided by its largest component so that
                // huge or tiny coordinates neither overflow nor underflow.
                let (dx, dy) = (o.x - s.x, o.y - s.y);
                let big = dx.abs().max(dy.abs());
                let m = Point::new(0.5 * s.x + 0.5 * o.x, 0.5 * s.y + 0.5 * o.y);
                poly = clip(&poly, dx / big, dy / big, m);
                if poly.is_empty() {
                    break;
                }
            }
            poly
        })
        .collect()
}

/// Circumcenter of a triangle.
pub fn circumcenter(a: Point, b: Point, c: Point) -> Point {
    let (ax, ay, bx, by) = (b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y);
    let (la, lb) = (ax * ax + ay * ay, bx * bx + by * by);
    let d = 2.0 * (ax * by - ay * bx);
    Point::new(a.x + (by * la - ay * lb) / d, a.y + (ax * lb - bx * la) / d)
}

/// Area of a polygon (positive when counterclockwise).
pub fn polygon_area(poly: &[Point]) -> f64 {
    let mut s = 0.0;
    for i in 0..poly.len() {
        let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
        s += p.x * q.y - q.x * p.y;
    }
    0.5 * s
}
