//! Triangle-adjacency mesh with ghost triangles, used by the incremental
//! (Bowyer–Watson) algorithm, constrained insertion and refinement.
//!
//! Every triangle stores its three vertices counterclockwise and, for each
//! vertex `i`, the neighbour across the opposite edge `(v[i+1], v[i+2])`. Each
//! convex-hull edge `u -> v` (outside on its left) carries a ghost triangle
//! `(u, v, GHOST)` whose third vertex is a symbolic point at infinity. Ghosts
//! make every vertex star closed and let points outside the hull be inserted
//! with the same cavity rule as points inside it.

use crate::Point;
use crate::order::Rng;
use crate::predicates::{incircle, orient2d};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

pub const GHOST: u32 = u32::MAX;
pub const NONE: u32 = u32::MAX;

/// FxHash-style hasher: much faster than SipHash for small integer keys.
#[derive(Default)]
pub struct FxHasher(u64);

impl Hasher for FxHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(b as u64);
        }
    }
    fn write_u32(&mut self, i: u32) {
        self.write_u64(i as u64);
    }
    fn write_u64(&mut self, i: u64) {
        self.0 = (self.0.rotate_left(5) ^ i).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}

pub type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

#[derive(Clone, Copy, Debug)]
pub struct Tri {
    pub v: [u32; 3],
    pub n: [u32; 3],
    pub alive: bool,
    /// Outside the meshed domain (exterior or hole); ghosts are always outside.
    pub outside: bool,
}

impl Tri {
    pub fn is_ghost(&self) -> bool {
        self.v[2] == GHOST
    }
    /// Directed edge opposite vertex `i`.
    pub fn edge(&self, i: usize) -> (u32, u32) {
        (self.v[(i + 1) % 3], self.v[(i + 2) % 3])
    }
}

/// Undirected key of an edge.
pub fn ekey(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

#[derive(Debug, PartialEq)]
pub enum Insert {
    Inserted,
    Duplicate(u32),
    /// Not placed yet: all points so far are collinear.
    Pending,
}

/// Why a constrained cavity could not be used.
#[derive(Debug)]
pub enum CavityError {
    /// This subsegment would end up inside the cavity (it occludes part of it).
    Occluded((u32, u32)),
    /// The cavity is not star-shaped from the new point.
    NotStarShaped,
}

pub struct Mesh {
    pub pts: Vec<Point>,
    pub tris: Vec<Tri>,
    free: Vec<u32>,
    /// One triangle incident to each vertex (NONE until placed).
    pub vtri: Vec<u32>,
    /// Constrained edges (subsegments) mapped to the input segment they lie on.
    pub subsegs: FxMap<(u32, u32), u32>,
    mark: Vec<u32>,
    epoch: u32,
    last: u32,
    rng: Rng,
    pending: Vec<u32>,
    /// Scratch buffers reused across insertions.
    half: Vec<((u32, u32), u32, usize)>,
    stack: Vec<u32>,
    pub dim2: bool,
    /// Check that every cavity is star-shaped (needed once constraints exist).
    pub checked: bool,
}

impl Mesh {
    pub fn new(pts: Vec<Point>) -> Mesh {
        let n = pts.len();
        Mesh {
            pts,
            tris: Vec::new(),
            free: Vec::new(),
            vtri: vec![NONE; n],
            subsegs: FxMap::default(),
            mark: Vec::new(),
            epoch: 0,
            last: NONE,
            rng: Rng(0x5eed),
            pending: Vec::new(),
            half: Vec::new(),
            stack: Vec::new(),
            dim2: false,
            checked: false,
        }
    }

    pub fn add_point(&mut self, p: Point) -> u32 {
        self.pts.push(p);
        self.vtri.push(NONE);
        (self.pts.len() - 1) as u32
    }

    /// Removes the most recently added point (it must not be in the mesh).
    pub fn pop_point(&mut self) {
        self.pts.pop();
        self.vtri.pop();
    }

    fn p(&self, v: u32) -> Point {
        self.pts[v as usize]
    }

    fn alloc(&mut self, t: Tri) -> u32 {
        if let Some(i) = self.free.pop() {
            self.tris[i as usize] = t;
            i
        } else {
            self.tris.push(t);
            self.mark.push(0);
            (self.tris.len() - 1) as u32
        }
    }

    pub fn is_constrained(&self, a: u32, b: u32) -> bool {
        a != GHOST && b != GHOST && !self.subsegs.is_empty() && self.subsegs.contains_key(&ekey(a, b))
    }

    /// Indices of live non-ghost triangles.
    pub fn real_triangles(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.tris.len()).filter(|&t| self.tris[t].alive && !self.tris[t].is_ghost())
    }

    fn set_back_pointer(&mut self, nb: u32, a: u32, b: u32, t: u32) {
        // In `nb`, the edge b -> a now borders `t`.
        let tr = &mut self.tris[nb as usize];
        for j in 0..3 {
            if tr.v[(j + 1) % 3] == b && tr.v[(j + 2) % 3] == a {
                tr.n[j] = t;
                return;
            }
        }
        debug_assert!(false, "neighbour does not share the edge");
    }

    /// Connects the unlinked edges of `new` triangles to each other.
    fn link(&mut self, new: &[u32]) {
        let mut half = std::mem::take(&mut self.half);
        half.clear();
        for &t in new {
            let tr = self.tris[t as usize];
            for i in 0..3 {
                if tr.n[i] == NONE {
                    half.push((tr.edge(i), t, i));
                }
            }
        }
        // A typical cavity has about six boundary edges: a linear scan beats
        // sorting there; large cavities (the first fan) sort.
        if half.len() <= 48 {
            for &((a, b), t, i) in &half {
                let m = half.iter().find(|h| h.0 == (b, a));
                debug_assert!(m.is_some(), "unmatched edge while linking");
                if let Some(m) = m {
                    self.tris[t as usize].n[i] = m.1;
                }
            }
        } else {
            half.sort_unstable_by_key(|h| h.0);
            for &((a, b), t, i) in &half {
                if let Ok(j) = half.binary_search_by_key(&(b, a), |h| h.0) {
                    self.tris[t as usize].n[i] = half[j].1;
                } else {
                    debug_assert!(false, "unmatched edge while linking");
                }
            }
        }
        self.half = half;
    }

    fn touch(&mut self, t: u32) {
        let tr = self.tris[t as usize];
        for &v in &tr.v {
            if v != GHOST {
                self.vtri[v as usize] = t;
            }
        }
        if !tr.is_ghost() {
            self.last = t;
        }
    }

    /// Inserts vertex `i` (already in `pts`) into a Delaunay triangulation.
    pub fn insert(&mut self, i: u32) -> Insert {
        let p = self.p(i);
        if !self.dim2 {
            return self.insert_pending(i);
        }
        let t = self.locate(p);
        let tr = self.tris[t as usize];
        if !tr.is_ghost() && !cfg!(quillmesh_bug = "duplicate_zero_area") {
            for &v in &tr.v {
                if self.p(v) == p {
                    return Insert::Duplicate(v);
                }
            }
        }
        match self.insert_with_seeds(i, &[t], None) {
            Ok(_) => Insert::Inserted,
            Err(e) => panic!("Delaunay insertion failed: {e:?}"),
        }
    }

    fn insert_pending(&mut self, i: u32) -> Insert {
        let p = self.p(i);
        if !cfg!(quillmesh_bug = "duplicate_zero_area") {
            for &q in &self.pending {
                if self.p(q) == p {
                    return Insert::Duplicate(q);
                }
            }
        }
        self.pending.push(i);
        if self.pending.len() < 3 {
            return Insert::Pending;
        }
        let (a, b) = (self.p(self.pending[0]), self.p(self.pending[1]));
        if orient2d(a, b, p) == 0.0 {
            return Insert::Pending;
        }
        // All earlier points are collinear: the Delaunay triangulation is the
        // fan from p to them, in order along their line.
        let mut line: Vec<u32> = self.pending[..self.pending.len() - 1].to_vec();
        let pts = &self.pts;
        line.sort_by(|&a, &b| {
            let (pa, pb) = (pts[a as usize], pts[b as usize]);
            pa.x.total_cmp(&pb.x).then(pa.y.total_cmp(&pb.y))
        });
        let mut new = Vec::new();
        let mut directed = Vec::new();
        for w in line.windows(2) {
            let v = if orient2d(self.p(w[0]), self.p(w[1]), p) > 0.0 {
                [w[0], w[1], i]
            } else {
                [w[1], w[0], i]
            };
            let tri = Tri {
                v,
                n: [NONE; 3],
                alive: true,
                outside: false,
            };
            for k in 0..3 {
                directed.push(tri.edge(k));
            }
            new.push(self.alloc(tri));
        }
        directed.sort_unstable();
        for t in new.clone() {
            let tr = self.tris[t as usize];
            for k in 0..3 {
                let (u, w) = tr.edge(k);
                if directed.binary_search(&(w, u)).is_err() {
                    let g = Tri {
                        v: [w, u, GHOST],
                        n: [NONE; 3],
                        alive: true,
                        outside: true,
                    };
                    new.push(self.alloc(g));
                }
            }
        }
        self.link(&new);
        for &t in &new {
            self.touch(t);
        }
        self.dim2 = true;
        self.pending.clear();
        Insert::Inserted
    }

    /// Does `p` lie strictly inside the circumcircle of `t`? For a ghost this
    /// is the open half-plane beyond its hull edge plus the open edge itself.
    pub fn conflict(&self, t: u32, p: Point) -> bool {
        let tr = &self.tris[t as usize];
        let (a, b) = (self.p(tr.v[0]), self.p(tr.v[1]));
        if tr.is_ghost() {
            let o = orient2d(a, b, p);
            o > 0.0 || (o == 0.0 && strictly_between(a, b, p))
        } else {
            incircle(a, b, self.p(tr.v[2]), p) > 0.0
        }
    }

    /// Visibility walk to a triangle whose closure contains `p`, or to the
    /// ghost whose hull edge `p` lies beyond.
    pub fn locate(&mut self, p: Point) -> u32 {
        let mut t = self.last;
        if t == NONE || t as usize >= self.tris.len() || !self.tris[t as usize].alive {
            t = self.real_triangles().next().expect("no triangles") as u32;
        }
        if self.tris[t as usize].is_ghost() {
            t = self.tris[t as usize].n[2];
        }
        let limit = 4 * self.tris.len() + 64;
        for _ in 0..limit {
            let tr = self.tris[t as usize];
            let off = self.rng.below(3);
            let mut next = NONE;
            for k in 0..3 {
                let i = (off + k) % 3;
                let (a, b) = tr.edge(i);
                if orient2d(self.p(a), self.p(b), p) < 0.0 {
                    next = tr.n[i];
                    break;
                }
            }
            if next == NONE {
                return t;
            }
            t = next;
            if self.tris[t as usize].is_ghost() {
                return t;
            }
        }
        self.locate_brute(p)
    }

    fn locate_brute(&self, p: Point) -> u32 {
        for t in 0..self.tris.len() {
            let tr = self.tris[t];
            if !tr.alive {
                continue;
            }
            if tr.is_ghost() {
                if orient2d(self.p(tr.v[0]), self.p(tr.v[1]), p) > 0.0 {
                    return t as u32;
                }
            } else if (0..3).all(|i| {
                let (a, b) = tr.edge(i);
                orient2d(self.p(a), self.p(b), p) >= 0.0
            }) {
                return t as u32;
            }
        }
        unreachable!("point location failed")
    }

    fn next_epoch(&mut self) -> u32 {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.mark.iter_mut().for_each(|m| *m = 0);
            self.epoch = 1;
        }
        self.epoch
    }

    /// The Bowyer–Watson cavity of `p`: all triangles reachable from `seeds`
    /// through unconstrained edges whose circumcircle strictly contains `p`.
    /// Seeds are included unconditionally. Members are marked with the epoch.
    pub fn cavity(&mut self, seeds: &[u32], p: Point) -> Vec<u32> {
        let ep = self.next_epoch();
        let mut cav = seeds.to_vec();
        for &s in seeds {
            self.mark[s as usize] = ep;
        }
        let mut stack = std::mem::take(&mut self.stack);
        stack.clear();
        stack.extend_from_slice(seeds);
        while let Some(t) = stack.pop() {
            let tr = self.tris[t as usize];
            for i in 0..3 {
                let nb = tr.n[i];
                if self.mark[nb as usize] == ep {
                    continue;
                }
                let (a, b) = tr.edge(i);
                if self.is_constrained(a, b) {
                    continue;
                }
                // Once constraints exist the hull edges are segments: a ghost
                // only joins a cavity as a seed (splitting a hull segment).
                if self.checked && self.tris[nb as usize].is_ghost() {
                    continue;
                }
                if self.conflict(nb, p) {
                    self.mark[nb as usize] = ep;
                    cav.push(nb);
                    stack.push(nb);
                }
            }
        }
        self.stack = stack;
        cav
    }

    /// Edges on the boundary of the last computed cavity, with the cavity
    /// triangle each one belongs to.
    pub fn cavity_boundary(&self, cav: &[u32]) -> Vec<(u32, u32, u32, u32)> {
        let mut out = Vec::new();
        for &t in cav {
            let tr = self.tris[t as usize];
            for i in 0..3 {
                if self.mark[tr.n[i] as usize] != self.epoch {
                    let (a, b) = tr.edge(i);
                    out.push((a, b, tr.n[i], t));
                }
            }
        }
        out
    }

    /// Checks the last computed cavity before it is retriangulated.
    pub fn validate_cavity(
        &self,
        cav: &[u32],
        p: Point,
        allowed: Option<(u32, u32)>,
    ) -> Result<(), CavityError> {
        for &t in cav {
            let tr = self.tris[t as usize];
            for i in 0..3 {
                let (a, b) = tr.edge(i);
                if self.mark[tr.n[i] as usize] == self.epoch {
                    if self.is_constrained(a, b) && Some(ekey(a, b)) != allowed {
                        return Err(CavityError::Occluded(ekey(a, b)));
                    }
                } else if a != GHOST && b != GHOST && orient2d(self.p(a), self.p(b), p) <= 0.0 {
                    if self.is_constrained(a, b) {
                        return Err(CavityError::Occluded(ekey(a, b)));
                    }
                    return Err(CavityError::NotStarShaped);
                }
            }
        }
        Ok(())
    }

    /// Replaces the last computed cavity by the fan of triangles joining its
    /// boundary to vertex `i`. Returns the new triangles.
    pub fn fill_cavity(&mut self, cav: &[u32], i: u32) -> Vec<u32> {
        // A real triangle grown out of a ghost lies in the (new) hull; otherwise
        // new triangles inherit the side of the cavity triangle they replace.
        let mut bnd: Vec<(u32, u32, u32, bool)> = Vec::with_capacity(cav.len() + 2);
        for &t in cav {
            let tr = self.tris[t as usize];
            for i in 0..3 {
                if self.mark[tr.n[i] as usize] != self.epoch {
                    let (a, b) = tr.edge(i);
                    bnd.push((a, b, tr.n[i], tr.outside && !tr.is_ghost()));
                }
            }
        }
        for &t in cav {
            self.tris[t as usize].alive = false;
            self.free.push(t);
        }
        let mut new = Vec::with_capacity(bnd.len());
        for (a, b, nb, outside) in bnd {
            let (v, n) = if a == GHOST {
                ([b, i, a], [NONE, nb, NONE])
            } else if b == GHOST {
                ([i, a, b], [nb, NONE, NONE])
            } else {
                ([a, b, i], [NONE, NONE, nb])
            };
            let ghost = a == GHOST || b == GHOST;
            let t = self.alloc(Tri {
                v,
                n,
                alive: true,
                outside: outside || ghost,
            });
            self.set_back_pointer(nb, a, b, t);
            new.push(t);
        }
        self.link(&new);
        for &t in &new {
            self.touch(t);
        }
        new
    }

    /// Cavity, validation and retriangulation in one step.
    pub fn insert_with_seeds(
        &mut self,
        i: u32,
        seeds: &[u32],
        allowed: Option<(u32, u32)>,
    ) -> Result<Vec<u32>, CavityError> {
        let p = self.p(i);
        let cav = self.cavity(seeds, p);
        if self.checked {
            self.validate_cavity(&cav, p, allowed)?;
        }
        Ok(self.fill_cavity(&cav, i))
    }

    /// Triangle with the directed edge `u -> w`, and the index of that edge.
    pub fn find_edge(&self, u: u32, w: u32) -> Option<(u32, usize)> {
        let t0 = self.vtri[u as usize];
        if t0 == NONE {
            return None;
        }
        let mut t = t0;
        loop {
            let tr = &self.tris[t as usize];
            let k = tr.v.iter().position(|&x| x == u)?;
            if tr.v[(k + 1) % 3] == w {
                return Some((t, (k + 2) % 3));
            }
            t = tr.n[(k + 1) % 3];
            if t == t0 {
                return None;
            }
        }
    }

    /// Triangles around vertex `u`, counterclockwise.
    pub fn star(&self, u: u32) -> Vec<u32> {
        let t0 = self.vtri[u as usize];
        let mut out = Vec::new();
        if t0 == NONE {
            return out;
        }
        let mut t = t0;
        loop {
            out.push(t);
            let tr = &self.tris[t as usize];
            let k = tr.v.iter().position(|&x| x == u).unwrap();
            t = tr.n[(k + 1) % 3];
            if t == t0 {
                return out;
            }
        }
    }

    /// Flips the edge opposite vertex `i` of triangle `t`. Returns the two
    /// triangles; the new diagonal joins `t`'s vertex `i` to the far vertex.
    pub fn flip(&mut self, t: u32, i: usize) -> (u32, u32) {
        let tr = self.tris[t as usize];
        let (a, b, c) = (tr.v[i], tr.v[(i + 1) % 3], tr.v[(i + 2) % 3]);
        let u = tr.n[i];
        let ur = self.tris[u as usize];
        let j = (0..3)
            .find(|&j| ur.v[(j + 1) % 3] == c && ur.v[(j + 2) % 3] == b)
            .unwrap();
        let d = ur.v[j];
        let tn_ab = tr.n[(i + 2) % 3];
        let tn_ca = tr.n[(i + 1) % 3];
        let un_dc = ur.n[(j + 2) % 3];
        let un_bd = ur.n[(j + 1) % 3];
        self.tris[t as usize] = Tri {
            v: [a, b, d],
            n: [un_bd, u, tn_ab],
            alive: true,
            outside: tr.outside,
        };
        self.tris[u as usize] = Tri {
            v: [a, d, c],
            n: [un_dc, tn_ca, t],
            alive: true,
            outside: tr.outside,
        };
        self.set_back_pointer(un_bd, b, d, t);
        self.set_back_pointer(tn_ca, c, a, u);
        self.touch(t);
        self.touch(u);
        (t, u)
    }
}

/// For collinear `a, b, p`: is `p` strictly between `a` and `b`?
pub fn strictly_between(a: Point, b: Point, p: Point) -> bool {
    if a.x != b.x {
        (a.x < p.x && p.x < b.x) || (b.x < p.x && p.x < a.x)
    } else {
        (a.y < p.y && p.y < b.y) || (b.y < p.y && p.y < a.y)
    }
}
