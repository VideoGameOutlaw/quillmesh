//! Shared test helpers: deterministic inputs, a PSLG suite and exact checkers.
#![allow(dead_code)]

use quillmesh::exact::{BigInt, ExactPoints};
use quillmesh::order::Rng;
use quillmesh::{Point, Pslg, TriMesh};
use std::collections::HashMap;

pub fn p(x: f64, y: f64) -> Point {
    Point::new(x, y)
}

pub fn random_points(n: usize, seed: u64) -> Vec<Point> {
    let mut r = Rng(seed);
    (0..n)
        .map(|_| {
            let x = r.unit();
            let y = r.unit();
            p(x, y)
        })
        .collect()
}

/// Point on the unit circle from the rational parametrisation (no trig).
pub fn circle_point(t: f64) -> Point {
    let d = 1.0 + t * t;
    p((1.0 - t * t) / d, 2.0 * t / d)
}

/// Closed polygon as a PSLG piece: adds points and segments, returns indices.
pub fn add_loop(g: &mut Pslg, pts: &[Point]) -> Vec<usize> {
    let base = g.points.len();
    g.points.extend_from_slice(pts);
    for i in 0..pts.len() {
        g.segments.push([base + i, base + (i + 1) % pts.len()]);
    }
    (base..base + pts.len()).collect()
}

/// `n`-gon approximating a circle of radius `r` around `c` (counterclockwise).
pub fn ring(c: Point, r: f64, n: usize, wobble: f64) -> Vec<Point> {
    // Walk around the circle with the rational parametrisation in four quarters.
    let mut out = Vec::new();
    let q = n / 4;
    for quarter in 0..4 {
        for k in 0..q {
            let t = k as f64 / q as f64; // tan(theta/2) in [0, 1): theta in [0, 90)
            let u = circle_point(t * 0.41421356237309503); // tan(22.5 deg) scales to a quarter
            let (x, y) = match quarter {
                0 => (u.x, u.y),
                1 => (-u.y, u.x),
                2 => (-u.x, -u.y),
                _ => (u.y, -u.x),
            };
            let rr = r * (1.0 + wobble * if (k + quarter) % 2 == 0 { 1.0 } else { -1.0 });
            out.push(p(c.x + rr * x, c.y + rr * y));
        }
    }
    out
}

pub fn polygon_area(pts: &[Point]) -> f64 {
    let mut s = 0.0;
    for i in 0..pts.len() {
        let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
        s += a.x * b.y - b.x * a.y;
    }
    0.5 * s
}

pub struct Shape {
    pub name: &'static str,
    pub pslg: Pslg,
    /// Area of the domain (outer loops minus holes).
    pub area: f64,
    pub holes: usize,
    /// Has input angles below the 20.7 degree bound.
    pub small_angles: bool,
}

/// The refinement suite: letters, a lake with islands, a gear, slivers and a 5 degree wedge.
pub fn suite() -> Vec<Shape> {
    let mut out = Vec::new();

    // Letter E.
    let e = [
        p(0.0, 0.0),
        p(5.0, 0.0),
        p(5.0, 1.0),
        p(1.2, 1.0),
        p(1.2, 2.5),
        p(4.0, 2.5),
        p(4.0, 3.5),
        p(1.2, 3.5),
        p(1.2, 5.0),
        p(5.0, 5.0),
        p(5.0, 6.0),
        p(0.0, 6.0),
    ];
    let mut g = Pslg::default();
    add_loop(&mut g, &e);
    out.push(Shape {
        name: "letter E",
        area: polygon_area(&e),
        pslg: g,
        holes: 0,
        small_angles: false,
    });

    // Letter A with a triangular counter (hole).
    let a = [
        p(0.0, 0.0),
        p(1.4, 0.0),
        p(2.0, 2.0),
        p(4.0, 2.0),
        p(4.6, 0.0),
        p(6.0, 0.0),
        p(3.6, 8.0),
        p(2.4, 8.0),
    ];
    let counter = [p(2.4, 3.2), p(3.6, 3.2), p(3.0, 6.0)];
    let mut g = Pslg::default();
    add_loop(&mut g, &a);
    add_loop(&mut g, &counter);
    g.holes.push(p(3.0, 4.0));
    out.push(Shape {
        name: "letter A",
        area: polygon_area(&a) - polygon_area(&counter),
        pslg: g,
        holes: 1,
        small_angles: false,
    });

    // Lake with two islands.
    let shore = ring(p(0.0, 0.0), 10.0, 48, 0.04);
    let isl1 = ring(p(-3.0, 2.0), 2.0, 16, 0.1);
    let isl2 = ring(p(4.0, -3.0), 1.5, 12, 0.0);
    let mut g = Pslg::default();
    add_loop(&mut g, &shore);
    add_loop(&mut g, &isl1);
    add_loop(&mut g, &isl2);
    g.holes.push(p(-3.0, 2.0));
    g.holes.push(p(4.0, -3.0));
    out.push(Shape {
        name: "lake with islands",
        area: polygon_area(&shore) - polygon_area(&isl1) - polygon_area(&isl2),
        pslg: g,
        holes: 2,
        small_angles: false,
    });

    // Gear: 16 teeth around an axle hole.
    let inner = ring(p(0.0, 0.0), 4.0, 64, 0.0);
    let outer = ring(p(0.0, 0.0), 5.0, 64, 0.0);
    let gear: Vec<Point> = (0..64)
        .map(|i| if (i / 2) % 2 == 0 { outer[i] } else { inner[i] })
        .collect();
    let axle = ring(p(0.0, 0.0), 1.5, 16, 0.0);
    let mut g = Pslg::default();
    add_loop(&mut g, &gear);
    add_loop(&mut g, &axle);
    g.holes.push(p(0.0, 0.0));
    out.push(Shape {
        name: "gear",
        area: polygon_area(&gear) - polygon_area(&axle),
        pslg: g,
        holes: 1,
        small_angles: false,
    });

    // Thin sliver strip: 20 by 0.05.
    let strip = [p(0.0, 0.0), p(20.0, 0.0), p(20.0, 0.05), p(0.0, 0.05)];
    let mut g = Pslg::default();
    add_loop(&mut g, &strip);
    out.push(Shape {
        name: "thin strip",
        area: polygon_area(&strip),
        pslg: g,
        holes: 0,
        small_angles: false,
    });

    // 5 degree wedge (tan 5 deg = 0.0874886635...).
    let wedge = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 0.874886635259240)];
    let mut g = Pslg::default();
    add_loop(&mut g, &wedge);
    out.push(Shape {
        name: "5 degree wedge",
        area: polygon_area(&wedge),
        pslg: g,
        holes: 0,
        small_angles: true,
    });

    // Two 5 degree spikes from one apex inside a box.
    let bx = [p(-1.0, -1.0), p(12.0, -1.0), p(12.0, 3.0), p(-1.0, 3.0)];
    let mut g = Pslg::default();
    add_loop(&mut g, &bx);
    let o = g.points.len();
    g.points
        .extend_from_slice(&[p(0.0, 0.0), p(10.0, 0.0), p(10.0, 0.874886635259240), p(9.0, 1.6)]);
    g.segments
        .extend_from_slice(&[[o, o + 1], [o, o + 2], [o, o + 3]]);
    out.push(Shape {
        name: "spikes in a box",
        area: polygon_area(&bx),
        pslg: g,
        holes: 0,
        small_angles: true,
    });

    out
}

/// Exact checks of a mesh: positive orientation, a valid manifold, boundary
/// edges constrained, every unconstrained interior edge locally Delaunay
/// (exact incircle), and V - E + F = 1 - holes. Returns twice the exact area.
pub fn check_mesh(m: &TriMesh, holes: usize) -> BigInt {
    let (area, euler) = check_mesh_any(m);
    assert_eq!(euler, 1 - holes as i64, "Euler characteristic");
    area
}

/// `check_mesh` without the Euler check: returns twice the exact area and
/// V - E + F, for meshes whose number of holes is not known in advance.
pub fn check_mesh_any(m: &TriMesh) -> (BigInt, i64) {
    let ex = ExactPoints::new(&m.points);
    let cons: std::collections::HashSet<(usize, usize)> = m
        .subsegments
        .iter()
        .map(|(e, _)| (e[0].min(e[1]), e[0].max(e[1])))
        .collect();
    let mut directed: HashMap<(usize, usize), usize> = HashMap::new();
    let mut area = BigInt::zero();
    for (ti, t) in m.triangles.iter().enumerate() {
        assert_eq!(
            ex.orient(t[0], t[1], t[2]),
            1,
            "triangle {t:?} is not counterclockwise"
        );
        area = area.add(&ex.cross(t[0], t[1], t[2]));
        for i in 0..3 {
            let e = (t[i], t[(i + 1) % 3]);
            assert!(
                directed.insert(e, ti).is_none(),
                "edge {e:?} used twice in one direction"
            );
        }
    }
    let mut undirected = std::collections::HashSet::new();
    for (&(a, b), &ti) in &directed {
        undirected.insert((a.min(b), a.max(b)));
        let key = (a.min(b), a.max(b));
        match directed.get(&(b, a)) {
            None => assert!(cons.contains(&key), "boundary edge {key:?} is not a segment"),
            Some(&tj) => {
                if cons.contains(&key) || a > b {
                    continue;
                }
                let t = m.triangles[ti];
                let apex = *t.iter().find(|&&v| v != a && v != b).unwrap();
                let far = *m.triangles[tj].iter().find(|&&v| v != a && v != b).unwrap();
                assert!(
                    ex.incircle(t[0], t[1], t[2], far) <= 0,
                    "edge {key:?} is not locally Delaunay (apex {apex})"
                );
            }
        }
    }
    let mut verts: Vec<usize> = m.triangles.iter().flatten().copied().collect();
    verts.sort_unstable();
    verts.dedup();
    let euler = verts.len() as i64 - undirected.len() as i64 + m.triangles.len() as i64;
    (area, euler)
}

/// Checks that every input segment is covered by a chain of subsegments.
pub fn check_segments_present(m: &TriMesh, g: &Pslg, map: impl Fn(usize) -> usize) {
    let mut by_seg: HashMap<usize, Vec<[usize; 2]>> = HashMap::new();
    for (e, s) in &m.subsegments {
        if let Some(s) = s {
            by_seg.entry(*s).or_default().push(*e);
        }
    }
    for (s, seg) in g.segments.iter().enumerate() {
        let (a, b) = (map(seg[0]), map(seg[1]));
        let pieces = by_seg.get(&s).unwrap_or_else(|| panic!("segment {s} missing"));
        // Walk the chain from a to b.
        let (mut cur, mut prev, mut len) = (a, usize::MAX, 0.0);
        for _ in 0..=pieces.len() {
            if cur == b {
                break;
            }
            let next = pieces
                .iter()
                .find_map(|e| {
                    let o = if e[0] == cur {
                        e[1]
                    } else if e[1] == cur {
                        e[0]
                    } else {
                        return None;
                    };
                    (o != prev).then_some(o)
                })
                .unwrap_or_else(|| panic!("segment {s} chain broken at {cur}"));
            let (pc, pn) = (m.points[cur], m.points[next]);
            len += ((pc.x - pn.x).powi(2) + (pc.y - pn.y).powi(2)).sqrt();
            prev = cur;
            cur = next;
        }
        assert_eq!(cur, b, "segment {s} chain does not reach its end");
        let (pa, pb) = (m.points[a], m.points[b]);
        let full = ((pa.x - pb.x).powi(2) + (pa.y - pb.y).powi(2)).sqrt();
        assert!(
            (len - full).abs() <= 1e-9 * full,
            "segment {s} pieces do not add up"
        );
    }
}

pub fn float_area(m: &TriMesh) -> f64 {
    m.triangles
        .iter()
        .map(|t| polygon_area(&[m.points[t[0]], m.points[t[1]], m.points[t[2]]]))
        .sum()
}
