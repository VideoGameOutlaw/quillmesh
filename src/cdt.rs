//! Constrained Delaunay triangulation of a planar straight-line graph (PSLG):
//! segment insertion by edge flipping, then removal of the exterior and of
//! holes by flood fill.

use crate::delaunay::{build_mesh, dedup};
use crate::mesh::{GHOST, Mesh, NONE, ekey};
use crate::predicates::{in_circumcircle, orient2d};
use crate::{Error, Point, scale};
use std::collections::VecDeque;

/// Planar straight-line graph: points, segments between them (by index), and
/// hole seed points.
#[derive(Clone, Debug, Default)]
pub struct Pslg {
    pub points: Vec<Point>,
    pub segments: Vec<[usize; 2]>,
    pub holes: Vec<Point>,
    /// Keep every triangle of the convex hull instead of removing the part
    /// outside the segments (Triangle's -c).
    pub keep_convex_hull: bool,
}

/// A finished mesh as plain data.
#[derive(Clone, Debug, Default)]
pub struct TriMesh {
    pub points: Vec<Point>,
    /// Counterclockwise triangles inside the domain.
    pub triangles: Vec<[usize; 3]>,
    /// Constrained edges, each with the input segment it lies on (`None` for
    /// convex-hull edges that refinement treated as segments).
    pub subsegments: Vec<([usize; 2], Option<usize>)>,
}

/// Working state shared with refinement.
pub(crate) struct Cdt {
    pub mesh: Mesh,
    /// Input segments as (distinct) vertex pairs.
    pub segs: Vec<[u32; 2]>,
    /// Number of input vertices (Steiner points come after them).
    pub n_input: usize,
    /// For each vertex, the input segment it was created on (NONE otherwise).
    pub seg_of: Vec<u32>,
    /// Number of input segments; refinement appends one pseudo-segment per
    /// convex-hull edge to `segs` after them.
    pub n_input_segs: usize,
    /// The mesh works on the input multiplied by `2^scale`.
    pub scale: i32,
    /// The distinct input points, unscaled.
    pub orig: Vec<Point>,
}

pub(crate) fn build(pslg: &Pslg) -> Result<Cdt, Error> {
    for (s, seg) in pslg.segments.iter().enumerate() {
        if seg[0] >= pslg.points.len() || seg[1] >= pslg.points.len() {
            return Err(Error::BadSegment(s));
        }
    }
    if let Some(i) = pslg
        .holes
        .iter()
        .position(|h| !h.x.is_finite() || !h.y.is_finite())
    {
        return Err(Error::NonFiniteHole(i));
    }
    let (orig, map) = dedup(&pslg.points)?;
    let n_input = orig.len();
    // Exact power-of-two scaling into the predicates' safe range (see scale.rs).
    let scale = scale::exponent_for(&orig)?;
    let pts: Vec<Point> = orig.iter().map(|&p| scale::scale_point(p, scale)).collect();
    let holes: Vec<Point> = pslg.holes.iter().map(|&p| scale::scale_point(p, scale)).collect();
    let mut mesh = build_mesh(&pts);
    mesh.checked = true;
    let segs: Vec<[u32; 2]> = pslg
        .segments
        .iter()
        .map(|s| [map[s[0]] as u32, map[s[1]] as u32])
        .collect();
    if mesh.dim2 {
        for (s, seg) in segs.iter().enumerate() {
            insert_segment(&mut mesh, seg[0], seg[1], s as u32)?;
        }
        classify(&mut mesh, &holes, !segs.is_empty() && !pslg.keep_convex_hull);
    }
    Ok(Cdt {
        mesh,
        segs,
        n_input,
        seg_of: vec![NONE; n_input],
        n_input_segs: pslg.segments.len(),
        scale,
        orig,
    })
}

/// Constrained Delaunay triangulation of a PSLG, with holes removed and, unless
/// `keep_convex_hull` is set (or there are no segments), the exterior too.
pub fn triangulate_pslg(pslg: &Pslg) -> Result<TriMesh, Error> {
    Ok(build(pslg)?.to_trimesh())
}

impl Cdt {
    /// Input segment (or hull pseudo-segment) of subsegment a-b.
    pub fn seg_of_edge(&self, a: u32, b: u32) -> u32 {
        self.mesh.subsegs[&ekey(a, b)]
    }

    pub fn to_trimesh(&self) -> TriMesh {
        let m = &self.mesh;
        let triangles = m
            .real_triangles()
            .filter(|&t| !m.tris[t].outside)
            .map(|t| {
                let v = m.tris[t].v;
                [v[0] as usize, v[1] as usize, v[2] as usize]
            })
            .collect();
        let mut subsegments: Vec<([usize; 2], Option<usize>)> = m
            .subsegs
            .iter()
            .map(|(&(a, b), &s)| {
                (
                    [a as usize, b as usize],
                    if s as usize >= self.n_input_segs {
                        None
                    } else {
                        Some(s as usize)
                    },
                )
            })
            .collect();
        subsegments.sort_unstable();
        let points = m
            .pts
            .iter()
            .enumerate()
            .map(|(i, &p)| {
                if i < self.n_input {
                    self.orig[i]
                } else {
                    scale::scale_point(p, -self.scale)
                }
            })
            .collect();
        TriMesh {
            points,
            triangles,
            subsegments,
        }
    }
}

fn dot_dir(a: Point, b: Point, x: Point) -> f64 {
    (x.x - a.x) * (b.x - a.x) + (x.y - a.y) * (b.y - a.y)
}

/// Inserts segment `a-b` (input segment `s`). A vertex lying exactly on the
/// segment splits it; crossing an existing segment is an error.
pub(crate) fn insert_segment(mesh: &mut Mesh, a: u32, b: u32, s: u32) -> Result<(), Error> {
    if a == b {
        return Ok(());
    }
    if mesh.find_edge(a, b).is_some() {
        mesh.subsegs.entry(ekey(a, b)).or_insert(s);
        return Ok(());
    }
    let (pa, pb) = (mesh.pts[a as usize], mesh.pts[b as usize]);
    let mut start = None;
    for t in mesh.star(a) {
        let tr = mesh.tris[t as usize];
        if tr.is_ghost() {
            continue;
        }
        let k = tr.v.iter().position(|&v| v == a).unwrap();
        let (x, y) = (tr.v[(k + 1) % 3], tr.v[(k + 2) % 3]);
        let (px, py) = (mesh.pts[x as usize], mesh.pts[y as usize]);
        let ox = orient2d(pa, px, pb);
        let oy = orient2d(pa, py, pb);
        for (o, v, pv) in [(ox, x, px), (oy, y, py)] {
            if o == 0.0 && dot_dir(pa, pb, pv) > 0.0 {
                // A vertex lies on the segment: insert the two pieces.
                insert_segment(mesh, a, v, s)?;
                return insert_segment(mesh, v, b, s);
            }
        }
        if ox > 0.0 && oy < 0.0 {
            start = Some((t, k));
            break;
        }
    }
    let (mut t, mut i) = start.expect("segment direction not found around its endpoint");
    let mut crossing = Vec::new();
    loop {
        let tr = mesh.tris[t as usize];
        let (u, w) = tr.edge(i);
        if let Some(&other) = mesh.subsegs.get(&ekey(u, w)) {
            return Err(Error::SegmentsCross(s as usize, other as usize));
        }
        crossing.push((u, w));
        let nt = tr.n[i];
        let ntr = mesh.tris[nt as usize];
        let j = (0..3)
            .find(|&j| ntr.v[(j + 1) % 3] == w && ntr.v[(j + 2) % 3] == u)
            .unwrap();
        let d = ntr.v[j];
        if d == b {
            break;
        }
        let pd = mesh.pts[d as usize];
        let od = orient2d(pa, pb, pd);
        if od == 0.0 {
            insert_segment(mesh, a, d, s)?;
            return insert_segment(mesh, d, b, s);
        }
        t = nt;
        i = if od > 0.0 { (j + 1) % 3 } else { (j + 2) % 3 };
    }
    // Flip crossing edges away (Sloan's method).
    let mut queue: VecDeque<(u32, u32)> = crossing.into();
    let mut new_edges = Vec::new();
    // Sloan's loop terminates on a valid triangulation; the budget turns a
    // corrupted mesh into a clear failure instead of a hang.
    let mut budget = 10_000 + 100 * queue.len() * queue.len();
    while let Some((u, w)) = queue.pop_front() {
        budget = budget
            .checked_sub(1)
            .expect("segment insertion did not converge: the mesh is corrupt");
        let (t, i) = mesh.find_edge(u, w).expect("crossing edge vanished");
        let tr = mesh.tris[t as usize];
        let p = tr.v[i];
        let ntr = mesh.tris[tr.n[i] as usize];
        let q = ntr.v[(0..3)
            .find(|&j| ntr.v[(j + 1) % 3] == w && ntr.v[(j + 2) % 3] == u)
            .unwrap()];
        let (pp, pq) = (mesh.pts[p as usize], mesh.pts[q as usize]);
        let o1 = orient2d(pp, pq, mesh.pts[u as usize]);
        let o2 = orient2d(pp, pq, mesh.pts[w as usize]);
        if (o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0) {
            mesh.flip(t, i);
            let crosses =
                p != a && p != b && q != a && q != b && orient2d(pa, pb, pp) * orient2d(pa, pb, pq) < 0.0;
            if crosses {
                queue.push_back((p, q));
            } else {
                new_edges.push((p, q));
            }
        } else {
            queue.push_back((u, w));
        }
    }
    mesh.subsegs.insert(ekey(a, b), s);
    legalize(mesh, new_edges);
    Ok(())
}

/// Lawson flips until every unconstrained edge on the stack (and every edge
/// uncovered by a flip) is locally Delaunay.
pub(crate) fn legalize(mesh: &mut Mesh, mut stack: Vec<(u32, u32)>) {
    let mut budget = 1000 + 50 * mesh.tris.len();
    while let Some((u, w)) = stack.pop() {
        if mesh.is_constrained(u, w) {
            continue;
        }
        let Some((t, i)) = mesh.find_edge(u, w) else {
            continue;
        };
        let tr = mesh.tris[t as usize];
        let nt = tr.n[i];
        let ntr = mesh.tris[nt as usize];
        if tr.is_ghost() || ntr.is_ghost() {
            continue;
        }
        let p = tr.v[i];
        let q = ntr.v[(0..3)
            .find(|&j| ntr.v[(j + 1) % 3] == w && ntr.v[(j + 2) % 3] == u)
            .unwrap()];
        let pt = |v: u32| mesh.pts[v as usize];
        // q is to the right of u -> w, so (u, w, q) is clockwise.
        if in_circumcircle(pt(u), pt(w), pt(q), pt(p)) {
            if budget == 0 {
                return;
            }
            budget -= 1;
            mesh.flip(t, i);
            stack.extend_from_slice(&[(u, p), (p, w), (w, q), (q, u)]);
        }
    }
}

/// Marks exterior triangles (reachable from the hull without crossing a
/// segment) and hole triangles (reachable from a hole seed) as outside.
pub(crate) fn classify(mesh: &mut Mesh, holes: &[Point], remove_exterior: bool) {
    let mut stack = Vec::new();
    for t in 0..mesh.tris.len() {
        let tr = mesh.tris[t];
        if !tr.alive || !tr.is_ghost() {
            continue;
        }
        let (u, v) = tr.edge(2);
        let nb = tr.n[2];
        if remove_exterior && !mesh.is_constrained(u, v) && !mesh.tris[nb as usize].outside {
            mesh.tris[nb as usize].outside = true;
            stack.push(nb);
        }
    }
    for &h in holes {
        let t = mesh.locate(h);
        if !mesh.tris[t as usize].outside {
            mesh.tris[t as usize].outside = true;
            stack.push(t);
        }
    }
    while let Some(t) = stack.pop() {
        let tr = mesh.tris[t as usize];
        for i in 0..3 {
            let nb = tr.n[i];
            let (a, b) = tr.edge(i);
            if mesh.tris[nb as usize].outside || a == GHOST || b == GHOST {
                continue;
            }
            if mesh.is_constrained(a, b) && !cfg!(quillmesh_bug = "flood_crosses_segments") {
                continue;
            }
            mesh.tris[nb as usize].outside = true;
            stack.push(nb);
        }
    }
}
