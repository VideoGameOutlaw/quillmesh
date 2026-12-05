//! Delaunay refinement (Ruppert's algorithm with Shewchuk's improvements):
//! split encroached subsegments, then insert off-centers of bad triangles.
//! Segments are split on concentric power-of-two shells around input
//! vertices, and triangles whose short edge is opposite a small input angle
//! are left alone, so refinement terminates even with small input angles.

use crate::cdt::{self, Cdt, Pslg, TriMesh};
use crate::detmath::{angle_deg, cos_deg};
use crate::mesh::{CavityError, FxMap, GHOST, NONE, ekey, strictly_between};
use crate::predicates::orient2d;
use crate::{Error, Point, scale};
use std::collections::VecDeque;

#[derive(Clone, Copy, Debug)]
pub struct RefineOptions {
    /// Minimum angle in degrees (Triangle's -q). Ruppert's algorithm with these
    /// improvements is guaranteed to terminate up to about 20.7 degrees and
    /// usually does up to about 33.
    pub min_angle: f64,
    /// Maximum triangle area (Triangle's -a).
    pub max_area: Option<f64>,
    /// Stop after this many Steiner points.
    pub max_steiner: usize,
}

impl Default for RefineOptions {
    fn default() -> Self {
        RefineOptions {
            min_angle: 20.7,
            max_area: None,
            max_steiner: 1_000_000,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct RefineStats {
    pub triangles: usize,
    pub vertices: usize,
    pub steiner_points: usize,
    pub segment_splits: usize,
    /// Smallest and largest angle over all triangles, in degrees.
    pub min_angle: f64,
    pub max_angle: f64,
    /// Triangles exempt from the bound because their shortest edge is opposite
    /// a small input angle (both ends on segments meeting at that angle).
    pub exempt_triangles: usize,
    /// Smallest angle over the triangles that are not exempt.
    pub min_angle_non_exempt: f64,
    /// Insertions abandoned because of numerical trouble, or because the new
    /// point would leave the range where the predicates are exact.
    pub skipped: usize,
    /// Segment splits whose point could not be put exactly (in floating point)
    /// on its subsegment, so it lies a rounding error off the input segment.
    /// Zero whenever every split found an exactly representable point, which
    /// is the usual case for integer or short binary-fraction coordinates.
    pub inexact_splits: usize,
    pub hit_limit: bool,
}

/// Is `p` strictly inside the diametral circle of segment `a-b`?
pub fn encroaches(p: Point, a: Point, b: Point) -> bool {
    let d = (a.x - p.x) * (b.x - p.x) + (a.y - p.y) * (b.y - p.y);
    if cfg!(quillmesh_bug = "closed_diametral") {
        d <= 0.0
    } else {
        d < 0.0
    }
}

struct Refiner {
    c: Cdt,
    opts: RefineOptions,
    cos_bound: f64,
    off_const: f64,
    segq: VecDeque<(u32, u32)>,
    triq: VecDeque<(u32, [u32; 3])>,
    failures: FxMap<(u32, u32), u8>,
    steiner: usize,
    splits: usize,
    skipped: usize,
    inexact: usize,
}

enum Walk {
    Found(u32),
    Blocked(u32, u32),
}

fn dist2(a: Point, b: Point) -> f64 {
    (a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y)
}

/// Delaunay refinement of a PSLG. Returns the mesh and statistics.
pub fn refine(pslg: &Pslg, mut opts: RefineOptions) -> Result<(TriMesh, RefineStats), Error> {
    if !(opts.min_angle.is_finite() && (0.0..60.0).contains(&opts.min_angle)) {
        return Err(Error::BadOption(
            "minimum angle must be at least 0 and below 60 degrees",
        ));
    }
    if let Some(a) = opts.max_area
        && !(a.is_finite() && a > 0.0)
    {
        return Err(Error::BadOption("maximum area must be positive and finite"));
    }
    let c = cdt::build(pslg)?;
    // The mesh lives in coordinates scaled by 2^scale; areas scale by 4^scale.
    if let Some(a) = opts.max_area {
        let scaled = scale::ldexp(a, 2 * c.scale);
        if scaled == 0.0 {
            return Err(Error::BadOption(
                "maximum area is too small for these coordinates",
            ));
        }
        opts.max_area = Some(scaled);
    }
    let cos_bound = cos_deg(opts.min_angle.clamp(0.0, 60.0));
    let off_const = if cos_bound >= 1.0 {
        f64::INFINITY
    } else {
        0.475 * ((1.0 + cos_bound) / (1.0 - cos_bound)).sqrt()
    };
    let mut r = Refiner {
        c,
        opts,
        cos_bound,
        off_const,
        segq: VecDeque::new(),
        triq: VecDeque::new(),
        failures: FxMap::default(),
        steiner: 0,
        splits: 0,
        skipped: 0,
        inexact: 0,
    };
    let mut hit_limit = false;
    if r.c.mesh.dim2 {
        hit_limit = r.run();
    }
    let mesh = r.c.to_trimesh();
    let mut stats = RefineStats {
        triangles: mesh.triangles.len(),
        vertices: mesh.points.len(),
        steiner_points: r.steiner,
        segment_splits: r.splits,
        min_angle: 180.0,
        max_angle: 0.0,
        min_angle_non_exempt: 180.0,
        skipped: r.skipped,
        inexact_splits: r.inexact,
        hit_limit,
        ..Default::default()
    };
    for t in r.c.mesh.real_triangles().filter(|&t| !r.c.mesh.tris[t].outside) {
        let v = r.c.mesh.tris[t].v.map(|i| r.c.mesh.pts[i as usize]);
        for k in 0..3 {
            let a = angle_deg(v[k], v[(k + 1) % 3], v[(k + 2) % 3]);
            stats.min_angle = stats.min_angle.min(a);
            stats.max_angle = stats.max_angle.max(a);
        }
        let m = (0..3)
            .map(|k| angle_deg(v[k], v[(k + 1) % 3], v[(k + 2) % 3]))
            .fold(180.0, f64::min);
        if r.exempt(t as u32) {
            stats.exempt_triangles += 1;
        } else {
            stats.min_angle_non_exempt = stats.min_angle_non_exempt.min(m);
        }
    }
    if mesh.triangles.is_empty() {
        stats.min_angle = 0.0;
        stats.min_angle_non_exempt = 0.0;
    }
    Ok((mesh, stats))
}

impl Refiner {
    fn pt(&self, v: u32) -> Point {
        self.c.mesh.pts[v as usize]
    }

    fn run(&mut self) -> bool {
        // Convex-hull edges bound the domain too. Each becomes a pseudo-segment
        // with its own id, so small angles between hull edges get the same
        // concentric shells and exemption as small angles between segments.
        let ghosts: Vec<(u32, u32)> = (0..self.c.mesh.tris.len())
            .filter(|&t| self.c.mesh.tris[t].alive && self.c.mesh.tris[t].is_ghost())
            .map(|t| self.c.mesh.tris[t].edge(2))
            .collect();
        for (u, v) in ghosts {
            if !self.c.mesh.subsegs.contains_key(&ekey(u, v)) {
                let id = self.c.segs.len() as u32;
                self.c.segs.push([u, v]);
                self.c.mesh.subsegs.insert(ekey(u, v), id);
            }
        }
        let keys: Vec<(u32, u32)> = self.c.mesh.subsegs.keys().copied().collect();
        for (a, b) in keys {
            if self.is_encroached(a, b) {
                self.segq.push_back((a, b));
            }
        }
        let all: Vec<u32> = self.c.mesh.real_triangles().map(|t| t as u32).collect();
        self.queue_bad(&all);
        // Every queued item either inserts a point or is dropped, except a few
        // retries; the iteration cap only guards against a broken mesh.
        let cap = 64 * self.opts.max_steiner.max(1000);
        for _ in 0..cap {
            if self.steiner >= self.opts.max_steiner {
                return true;
            }
            if let Some((a, b)) = self.segq.pop_front() {
                self.split_segment(a, b);
            } else if let Some((t, v)) = self.triq.pop_front() {
                self.handle_bad(t, v);
            } else {
                return false;
            }
        }
        true
    }

    fn push_seg(&mut self, e: (u32, u32), front: bool) {
        if self.failures.get(&ekey(e.0, e.1)).copied().unwrap_or(0) >= 8 {
            return;
        }
        if front {
            self.segq.push_front(e)
        } else {
            self.segq.push_back(e)
        }
    }

    fn stuck(&self, e: (u32, u32)) -> bool {
        self.failures.get(&ekey(e.0, e.1)).copied().unwrap_or(0) >= 8
    }

    fn fail(&mut self, e: (u32, u32)) {
        *self.failures.entry(ekey(e.0, e.1)).or_insert(0) += 1;
    }

    /// Is subsegment a-b encroached by the apex of an adjacent inside triangle?
    fn is_encroached(&self, a: u32, b: u32) -> bool {
        let m = &self.c.mesh;
        for (u, w) in [(a, b), (b, a)] {
            if let Some((t, i)) = m.find_edge(u, w) {
                let tr = m.tris[t as usize];
                if !tr.outside && !tr.is_ghost() && encroaches(self.pt(tr.v[i]), self.pt(a), self.pt(b)) {
                    return true;
                }
            }
        }
        false
    }

    /// Shortest edge of triangle `t` as (vertex opposite, edge endpoints).
    fn shortest(&self, t: u32) -> (usize, [Point; 3]) {
        let v = self.c.mesh.tris[t as usize].v.map(|i| self.pt(i));
        let l = [dist2(v[1], v[2]), dist2(v[2], v[0]), dist2(v[0], v[1])];
        let k = if l[0] <= l[1] && l[0] <= l[2] {
            0
        } else if l[1] <= l[2] {
            1
        } else {
            2
        };
        (k, v)
    }

    /// Larger than the area limit.
    fn too_big(&self, t: u32) -> bool {
        let Some(max) = self.opts.max_area else {
            return false;
        };
        let v = self.c.mesh.tris[t as usize].v.map(|i| self.pt(i));
        0.5 * orient2d(v[0], v[1], v[2]).abs() > max
    }

    fn is_bad(&self, t: u32) -> bool {
        if self.too_big(t) {
            return true;
        }
        let (k, v) = self.shortest(t);
        let (a, b, c) = (v[k], v[(k + 1) % 3], v[(k + 2) % 3]);
        // Smallest angle is at `a`, opposite the shortest edge b-c.
        let (lb, lc, la) = (dist2(a, c), dist2(a, b), dist2(b, c));
        (lb + lc - la) > 2.0 * self.cos_bound * (lb * lc).sqrt()
    }

    /// The shortest edge joins two Steiner points on different input segments
    /// that share an endpoint, at equal distance from it: the triangle is skinny
    /// because of the small input angle there, and splitting it would not help.
    fn exempt(&self, t: u32) -> bool {
        let tr = self.c.mesh.tris[t as usize];
        let (k, _) = self.shortest(t);
        let (u, w) = (tr.v[(k + 1) % 3] as usize, tr.v[(k + 2) % 3] as usize);
        let seg_of = |v: usize| self.c.seg_of.get(v).copied().unwrap_or(NONE);
        let (su, sw) = (seg_of(u), seg_of(w));
        if su == NONE || sw == NONE || su == sw {
            return false;
        }
        let (s1, s2) = (self.c.segs[su as usize], self.c.segs[sw as usize]);
        for z in s1 {
            if s2.contains(&z) {
                let pz = self.pt(z);
                let (du, dw) = (dist2(pz, self.pt(u as u32)), dist2(pz, self.pt(w as u32)));
                return (du - dw).abs() <= 1e-6 * du.max(dw);
            }
        }
        false
    }

    fn queue_bad(&mut self, tris: &[u32]) {
        for &t in tris {
            let tr = self.c.mesh.tris[t as usize];
            if tr.alive && !tr.outside && !tr.is_ghost() && self.is_bad(t) {
                self.triq.push_back((t, tr.v));
            }
        }
    }

    fn after_insert(&mut self, new: &[u32]) {
        for &t in new {
            let tr = self.c.mesh.tris[t as usize];
            if tr.is_ghost() || tr.outside {
                continue;
            }
            for i in 0..3 {
                let (a, b) = tr.edge(i);
                if self.c.mesh.is_constrained(a, b) && encroaches(self.pt(tr.v[i]), self.pt(a), self.pt(b)) {
                    self.push_seg((a, b), false);
                }
            }
        }
        self.queue_bad(new);
    }

    /// Where to split subsegment a-b: the midpoint, or, if exactly one end is
    /// an input vertex, a power-of-two distance from it (concentric shells).
    ///
    /// The point must be exactly on the subsegment's line (`orient2d == 0`);
    /// both ends are then exactly on the input segment, and by induction so is
    /// every split point. Parameters with few bits keep the products exact:
    /// a midpoint tries 1/2, 3/8, 5/8, 1/4 and 3/4 (from either end), a shell
    /// point its parameter rounded to 32 to 48 bits (it moves by at most
    /// 2^-33 of its distance; the small-angle exemption compares distances to
    /// 1e-6). Returns the point and whether it is exactly on the line; if no
    /// candidate is, the plain rounded point is used.
    fn split_point(&self, a: u32, b: u32) -> (Point, bool) {
        let (pa, pb) = (self.pt(a), self.pt(b));
        let ia = (a as usize) < self.c.n_input;
        let ib = (b as usize) < self.c.n_input;
        let on_line = |c: Point| orient2d(pa, pb, c) == 0.0 && strictly_between(pa, pb, c);
        let at = |z: Point, o: Point, t: f64| Point::new(z.x + (o.x - z.x) * t, z.y + (o.y - z.y) * t);
        if ia == ib {
            let m = Point::new(0.5 * (pa.x + pb.x), 0.5 * (pa.y + pb.y));
            if on_line(m) {
                return (m, true);
            }
            for t in [0.5, 0.375, 0.625, 0.25, 0.75] {
                for c in [at(pa, pb, t), at(pb, pa, t)] {
                    if on_line(c) {
                        return (c, true);
                    }
                }
            }
            return (m, false);
        }
        let (z, o) = if ia { (pa, pb) } else { (pb, pa) };
        let len = dist2(z, o).sqrt();
        let mut d = 1.0f64;
        while d > len * (2.0 / 3.0) {
            d *= 0.5;
        }
        while d < len / 3.0 {
            d *= 2.0;
        }
        let f = d / len;
        // Measured along the whole input segment, the parameter's bits do not
        // pile up as the subsegment shrinks toward the input vertex.
        let [sa, sb] = self.c.segs[self.c.seg_of_edge(a, b) as usize];
        let (qa, qb) = (self.pt(sa), self.pt(sb));
        let dir = if (qb.x - qa.x) * (o.x - z.x) + (qb.y - qa.y) * (o.y - z.y) >= 0.0 {
            Point::new(qb.x - qa.x, qb.y - qa.y)
        } else {
            Point::new(qa.x - qb.x, qa.y - qb.y)
        };
        let g = d / (dir.x * dir.x + dir.y * dir.y).sqrt();
        for bits in [32, 36, 40, 44, 48] {
            let k = (1u64 << bits) as f64;
            let tg = (g * k).round() / k;
            let t = (f * k).round() / k;
            let along = Point::new(z.x + dir.x * tg, z.y + dir.y * tg);
            for c in [along, at(z, o, t), at(o, z, 1.0 - t)] {
                if on_line(c) {
                    return (c, true);
                }
            }
        }
        let c = at(z, o, f);
        (c, on_line(c))
    }

    fn split_segment(&mut self, a: u32, b: u32) {
        let Some((t, i)) = self.c.mesh.find_edge(a, b) else {
            return;
        };
        let key = ekey(a, b);
        let Some(&s) = self.c.mesh.subsegs.get(&key) else {
            return;
        };
        let (p, exact) = self.split_point(a, b);
        if !scale::safe_point(p) || p == self.pt(a) || p == self.pt(b) {
            // Too fine for exact predicates (or no room left): leave it.
            self.fail((a, b));
            self.skipped += 1;
            return;
        }
        let nt = self.c.mesh.tris[t as usize].n[i];
        let vi = self.c.mesh.add_point(p);
        self.c.seg_of.push(s);
        match self.c.mesh.insert_with_seeds(vi, &[t, nt], Some(key)) {
            Ok(new) => {
                let m = &mut self.c.mesh;
                m.subsegs.remove(&key);
                m.subsegs.insert(ekey(a, vi), s);
                m.subsegs.insert(ekey(vi, b), s);
                self.steiner += 1;
                self.splits += 1;
                self.inexact += usize::from(!exact);
                self.after_insert(&new);
            }
            Err(err) => {
                self.c.mesh.pop_point();
                self.c.seg_of.pop();
                self.fail((a, b));
                if let CavityError::Occluded(e) = err {
                    self.push_seg((a, b), true);
                    self.push_seg(e, true);
                } else {
                    self.skipped += 1;
                }
            }
        }
    }

    /// Off-center (Üngör) or circumcenter of a bad triangle.
    fn steiner_point(&self, t: u32) -> Point {
        let (k, v) = self.shortest(t);
        let (r, p, q) = (v[k], v[(k + 1) % 3], v[(k + 2) % 3]);
        let (ax, ay, bx, by) = (q.x - p.x, q.y - p.y, r.x - p.x, r.y - p.y);
        let (la, lb) = (ax * ax + ay * ay, bx * bx + by * by);
        let d = 2.0 * (ax * by - ay * bx);
        let cc = Point::new(p.x + (by * la - ay * lb) / d, p.y + (ax * lb - bx * la) / d);
        let m = Point::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y));
        let dist = dist2(cc, m).sqrt();
        let off = self.off_const * la.sqrt();
        if dist > off {
            let f = off / dist;
            Point::new(m.x + (cc.x - m.x) * f, m.y + (cc.y - m.y) * f)
        } else {
            cc
        }
    }

    /// Straight walk from the centroid of `t` towards `c`, stopping at segments.
    fn walk(&self, t: u32, c: Point) -> Walk {
        let m = &self.c.mesh;
        let v = m.tris[t as usize].v.map(|i| self.pt(i));
        let g = Point::new((v[0].x + v[1].x + v[2].x) / 3.0, (v[0].y + v[1].y + v[2].y) / 3.0);
        let (mut cur, mut from) = (t, NONE);
        for _ in 0..m.tris.len() + 8 {
            let tr = m.tris[cur as usize];
            let mut exit = None;
            let mut fallback = None;
            for i in 0..3 {
                if tr.n[i] == from {
                    continue;
                }
                let (a, b) = tr.edge(i);
                let (pa, pb) = (self.pt(a), self.pt(b));
                if orient2d(pa, pb, c) < 0.0 {
                    fallback.get_or_insert(i);
                    if orient2d(g, c, pa) <= 0.0 && orient2d(g, c, pb) >= 0.0 {
                        exit = Some(i);
                        break;
                    }
                }
            }
            let Some(i) = exit.or(fallback) else {
                return Walk::Found(cur);
            };
            let (a, b) = tr.edge(i);
            if m.is_constrained(a, b) || m.tris[tr.n[i] as usize].is_ghost() {
                return Walk::Blocked(a, b);
            }
            from = cur;
            cur = tr.n[i];
        }
        Walk::Found(cur)
    }

    fn handle_bad(&mut self, t: u32, verts: [u32; 3]) {
        let tr = self.c.mesh.tris[t as usize];
        // The small-angle exemption excuses the angle, never the area limit.
        if !tr.alive || tr.v != verts || tr.outside || !self.is_bad(t) || (self.exempt(t) && !self.too_big(t))
        {
            return;
        }
        let c = self.steiner_point(t);
        if !scale::safe_point(c) {
            self.skipped += 1;
            return;
        }
        let lt = match self.walk(t, c) {
            Walk::Blocked(a, b) => {
                if self.stuck((a, b)) {
                    self.skipped += 1;
                } else {
                    self.push_seg((a, b), false);
                    self.triq.push_back((t, verts));
                }
                return;
            }
            Walk::Found(lt) => lt,
        };
        let ltr = self.c.mesh.tris[lt as usize];
        if ltr.v.iter().any(|&v| v != GHOST && self.pt(v) == c) {
            self.skipped += 1;
            return;
        }
        let vi = self.c.mesh.add_point(c);
        self.c.seg_of.push(NONE);
        let cav = self.c.mesh.cavity(&[lt], c);
        let enc: Vec<(u32, u32)> = self
            .c
            .mesh
            .cavity_boundary(&cav)
            .into_iter()
            .filter(|&(a, b, _, _)| self.c.mesh.is_constrained(a, b) && encroaches(c, self.pt(a), self.pt(b)))
            .map(|(a, b, _, _)| (a, b))
            .collect();
        let check = self.c.mesh.validate_cavity(&cav, c, None);
        if !enc.is_empty() || check.is_err() {
            self.c.mesh.pop_point();
            self.c.seg_of.pop();
            let mut pushed = false;
            for e in enc {
                if !self.stuck(e) {
                    self.push_seg(e, false);
                    pushed = true;
                }
            }
            if let Err(CavityError::Occluded(e)) = check
                && !self.stuck(e)
            {
                self.fail(e);
                self.push_seg(e, false);
                pushed = true;
            }
            if pushed {
                self.triq.push_back((t, verts));
            } else {
                self.skipped += 1;
            }
            return;
        }
        let new = self.c.mesh.fill_cavity(&cav, vi);
        self.steiner += 1;
        self.after_insert(&new);
    }
}
