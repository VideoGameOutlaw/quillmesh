//! Guibas–Stolfi divide-and-conquer Delaunay triangulation on a quad-edge
//! structure ("Primitives for the manipulation of general subdivisions and the
//! computation of Voronoi diagrams", 1985). Points must be distinct and sorted
//! lexicographically by (x, y).

use crate::Point;
use crate::predicates::{in_circumcircle, orient2d};

/// Quad-edge store: edge record `e` has four directed versions `e*4 .. e*4+3`
/// (edge, rotated dual, reverse, reverse dual).
struct QuadEdges {
    next: Vec<u32>,
    org: Vec<u32>,
    alive: Vec<bool>,
}

fn rot(e: u32) -> u32 {
    (e & !3) | ((e + 1) & 3)
}
fn sym(e: u32) -> u32 {
    e ^ 2
}
fn rot_inv(e: u32) -> u32 {
    (e & !3) | ((e + 3) & 3)
}

impl QuadEdges {
    fn onext(&self, e: u32) -> u32 {
        self.next[e as usize]
    }
    fn oprev(&self, e: u32) -> u32 {
        rot(self.onext(rot(e)))
    }
    fn lnext(&self, e: u32) -> u32 {
        rot(self.onext(rot_inv(e)))
    }
    fn rprev(&self, e: u32) -> u32 {
        self.onext(sym(e))
    }
    fn org(&self, e: u32) -> u32 {
        self.org[e as usize]
    }
    fn dest(&self, e: u32) -> u32 {
        self.org[sym(e) as usize]
    }

    fn make_edge(&mut self, a: u32, b: u32) -> u32 {
        let e = self.next.len() as u32;
        self.next.extend_from_slice(&[e, e + 3, e + 2, e + 1]);
        self.org.extend_from_slice(&[a, u32::MAX, b, u32::MAX]);
        self.alive.push(true);
        e
    }

    fn splice(&mut self, a: u32, b: u32) {
        let alpha = rot(self.onext(a));
        let beta = rot(self.onext(b));
        self.next.swap(a as usize, b as usize);
        self.next.swap(alpha as usize, beta as usize);
    }

    fn connect(&mut self, a: u32, b: u32) -> u32 {
        let e = self.make_edge(self.dest(a), self.org(b));
        self.splice(e, self.lnext(a));
        self.splice(sym(e), b);
        e
    }

    fn delete(&mut self, e: u32) {
        self.splice(e, self.oprev(e));
        self.splice(sym(e), self.oprev(sym(e)));
        self.alive[(e / 4) as usize] = false;
    }
}

struct Dc<'a> {
    q: QuadEdges,
    pts: &'a [Point],
}

impl Dc<'_> {
    fn p(&self, v: u32) -> Point {
        self.pts[v as usize]
    }
    fn ccw(&self, a: u32, b: u32, c: u32) -> bool {
        orient2d(self.p(a), self.p(b), self.p(c)) > 0.0
    }
    fn right_of(&self, x: u32, e: u32) -> bool {
        self.ccw(x, self.q.dest(e), self.q.org(e))
    }
    fn left_of(&self, x: u32, e: u32) -> bool {
        self.ccw(x, self.q.org(e), self.q.dest(e))
    }
    fn in_circle(&self, a: u32, b: u32, c: u32, d: u32) -> bool {
        in_circumcircle(self.p(a), self.p(b), self.p(c), self.p(d))
    }

    /// Triangulates sorted points `lo..hi`; returns (ccw hull edge out of the
    /// leftmost point, cw hull edge out of the rightmost point).
    fn build(&mut self, lo: u32, hi: u32) -> (u32, u32) {
        let n = hi - lo;
        if n == 2 {
            let a = self.q.make_edge(lo, lo + 1);
            return (a, sym(a));
        }
        if n == 3 {
            let (s0, s1, s2) = (lo, lo + 1, lo + 2);
            let a = self.q.make_edge(s0, s1);
            let b = self.q.make_edge(s1, s2);
            self.q.splice(sym(a), b);
            if self.ccw(s0, s1, s2) {
                self.q.connect(b, a);
                return (a, sym(b));
            } else if self.ccw(s0, s2, s1) {
                let c = self.q.connect(b, a);
                return (sym(c), c);
            }
            return (a, sym(b));
        }
        let mid = lo + n / 2;
        let (mut ldo, mut ldi) = self.build(lo, mid);
        let (mut rdi, mut rdo) = self.build(mid, hi);
        // Lower common tangent.
        loop {
            if self.left_of(self.q.org(rdi), ldi) {
                ldi = self.q.lnext(ldi);
            } else if self.right_of(self.q.org(ldi), rdi) {
                rdi = self.q.rprev(rdi);
            } else {
                break;
            }
        }
        let mut basel = self.q.connect(sym(rdi), ldi);
        if self.q.org(ldi) == self.q.org(ldo) {
            ldo = sym(basel);
        }
        if self.q.org(rdi) == self.q.org(rdo) {
            rdo = basel;
        }
        // Merge upward, one cross edge at a time.
        loop {
            let mut lcand = self.q.onext(sym(basel));
            if self.right_of(self.q.dest(lcand), basel) {
                while self.in_circle(
                    self.q.dest(basel),
                    self.q.org(basel),
                    self.q.dest(lcand),
                    self.q.dest(self.q.onext(lcand)),
                ) {
                    let t = self.q.onext(lcand);
                    self.q.delete(lcand);
                    lcand = t;
                }
            }
            let mut rcand = self.q.oprev(basel);
            if self.right_of(self.q.dest(rcand), basel) {
                while self.in_circle(
                    self.q.dest(basel),
                    self.q.org(basel),
                    self.q.dest(rcand),
                    self.q.dest(self.q.oprev(rcand)),
                ) {
                    let t = self.q.oprev(rcand);
                    self.q.delete(rcand);
                    rcand = t;
                }
            }
            let lvalid = self.right_of(self.q.dest(lcand), basel);
            let rvalid = self.right_of(self.q.dest(rcand), basel);
            if !lvalid && !rvalid {
                break;
            }
            if !lvalid
                || (rvalid
                    && self.in_circle(
                        self.q.dest(lcand),
                        self.q.org(lcand),
                        self.q.org(rcand),
                        self.q.dest(rcand),
                    ))
            {
                basel = self.q.connect(rcand, sym(basel));
            } else {
                basel = self.q.connect(sym(basel), sym(lcand));
            }
        }
        (ldo, rdo)
    }
}

/// Delaunay triangles (counterclockwise) of distinct, lexicographically sorted
/// points. Returns no triangles when the points are collinear.
pub fn triangulate_sorted(pts: &[Point]) -> Vec<[u32; 3]> {
    if pts.len() < 3 {
        return Vec::new();
    }
    let mut dc = Dc {
        q: QuadEdges {
            next: Vec::new(),
            org: Vec::new(),
            alive: Vec::new(),
        },
        pts,
    };
    dc.build(0, pts.len() as u32);
    // Every face whose boundary is a counterclockwise 3-cycle is a triangle.
    let q = &dc.q;
    let mut seen = vec![false; q.next.len()];
    let mut out = Vec::new();
    for rec in 0..q.alive.len() {
        if !q.alive[rec] {
            continue;
        }
        for e in [rec as u32 * 4, rec as u32 * 4 + 2] {
            if seen[e as usize] {
                continue;
            }
            let e1 = q.lnext(e);
            let e2 = q.lnext(e1);
            seen[e as usize] = true;
            seen[e1 as usize] = true;
            seen[e2 as usize] = true;
            if q.lnext(e2) == e {
                let (a, b, c) = (q.org(e), q.org(e1), q.org(e2));
                if dc.ccw(a, b, c) {
                    out.push([a, b, c]);
                }
            }
        }
    }
    out
}
