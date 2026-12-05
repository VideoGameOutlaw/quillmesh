//! Delaunay triangulation of a point set, by two independent algorithms.

use crate::mesh::Mesh;
use crate::{Error, Point, dc, order, scale};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Algorithm {
    /// Bowyer–Watson with ghost triangles, walking point location and BRIO order.
    Incremental,
    /// Guibas–Stolfi divide and conquer on a quad-edge structure.
    DivideAndConquer,
}

/// A triangulation of the distinct input points.
#[derive(Clone, Debug)]
pub struct Triangulation {
    /// Distinct points, in order of first appearance in the input.
    pub points: Vec<Point>,
    /// For each input point, its index in `points` (duplicates share one).
    pub input_to_vertex: Vec<usize>,
    /// Counterclockwise triangles.
    pub triangles: Vec<[usize; 3]>,
}

impl Triangulation {
    /// True when there are at least two distinct points and all are collinear
    /// (or fewer than three distinct points): no triangles exist.
    pub fn is_degenerate(&self) -> bool {
        self.triangles.is_empty()
    }

    /// Triangles rotated to start at their smallest vertex, then sorted, so two
    /// triangulations of the same points can be compared directly.
    pub fn canonical(&self) -> Vec<[usize; 3]> {
        canonical(&self.triangles)
    }

    /// Undirected edges, sorted. For degenerate (collinear) input this is the
    /// path through the points in order along their line.
    pub fn edges(&self) -> Vec<[usize; 2]> {
        let mut e: Vec<[usize; 2]> = Vec::new();
        if self.triangles.is_empty() {
            let mut idx: Vec<usize> = (0..self.points.len()).collect();
            let p = &self.points;
            idx.sort_by(|&a, &b| p[a].x.total_cmp(&p[b].x).then(p[a].y.total_cmp(&p[b].y)));
            for w in idx.windows(2) {
                e.push([w[0].min(w[1]), w[0].max(w[1])]);
            }
        }
        for t in &self.triangles {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                e.push([a.min(b), a.max(b)]);
            }
        }
        e.sort_unstable();
        e.dedup();
        e
    }
}

pub fn canonical(tris: &[[usize; 3]]) -> Vec<[usize; 3]> {
    let mut out: Vec<[usize; 3]> = tris
        .iter()
        .map(|t| {
            let k = (0..3).min_by_key(|&i| t[i]).unwrap();
            [t[k], t[(k + 1) % 3], t[(k + 2) % 3]]
        })
        .collect();
    out.sort_unstable();
    out
}

/// Removes exact duplicates. Returns (distinct points, input -> distinct index).
pub fn dedup(points: &[Point]) -> Result<(Vec<Point>, Vec<usize>), Error> {
    if let Some(i) = points.iter().position(|p| !p.x.is_finite() || !p.y.is_finite()) {
        return Err(Error::NonFinite(i));
    }
    if cfg!(quillmesh_bug = "duplicate_zero_area") {
        return Ok((points.to_vec(), (0..points.len()).collect()));
    }
    let mut idx: Vec<usize> = (0..points.len()).collect();
    // == treats 0.0 and -0.0 alike; sort with partial_cmp to match. The index
    // breaks ties, so an unstable sort is deterministic.
    idx.sort_unstable_by(|&a, &b| {
        let (p, q) = (points[a], points[b]);
        p.x.partial_cmp(&q.x)
            .unwrap()
            .then(p.y.partial_cmp(&q.y).unwrap())
            .then(a.cmp(&b))
    });
    let mut first = vec![usize::MAX; points.len()];
    for w in 0..idx.len() {
        let i = idx[w];
        first[i] = if w > 0 && points[idx[w - 1]] == points[i] {
            first[idx[w - 1]]
        } else {
            i
        };
    }
    let mut map = vec![usize::MAX; points.len()];
    let mut out = Vec::new();
    for i in 0..points.len() {
        if first[i] == i {
            map[i] = out.len();
            out.push(points[i]);
        } else {
            map[i] = map[first[i]];
        }
    }
    Ok((out, map))
}

/// Builds the incremental mesh over distinct points (BRIO insertion order).
pub(crate) fn build_mesh(points: &[Point]) -> Mesh {
    let mut mesh = Mesh::new(points.to_vec());
    let mut idx: Vec<usize> = (0..points.len()).collect();
    order::brio(points, &mut idx, 0x51_7c_c1);
    for i in idx {
        mesh.insert(i as u32);
    }
    mesh
}

/// Delaunay triangulation of `points`. Duplicates are merged; fully collinear
/// input gives no triangles. Where four or more points are cocircular the two
/// algorithms may choose different (equally valid) diagonals.
pub fn triangulate(points: &[Point], algo: Algorithm) -> Result<Triangulation, Error> {
    let (orig, map) = dedup(points)?;
    // Tiny or huge input is scaled by a power of two (exact) into the range
    // where the predicates are exact; the triangles do not change.
    let k = scale::exponent_for(&orig)?;
    let scaled: Vec<Point>;
    let pts: &[Point] = if k == 0 {
        &orig
    } else {
        scaled = orig.iter().map(|&p| scale::scale_point(p, k)).collect();
        &scaled
    };
    let triangles = match algo {
        Algorithm::Incremental => {
            let mesh = build_mesh(pts);
            mesh.real_triangles()
                .map(|t| {
                    let v = mesh.tris[t].v;
                    [v[0] as usize, v[1] as usize, v[2] as usize]
                })
                .collect()
        }
        Algorithm::DivideAndConquer => {
            let mut idx: Vec<usize> = (0..pts.len()).collect();
            // Points are distinct, so the unstable sort is deterministic.
            idx.sort_unstable_by(|&a, &b| pts[a].x.total_cmp(&pts[b].x).then(pts[a].y.total_cmp(&pts[b].y)));
            let sorted: Vec<Point> = idx.iter().map(|&i| pts[i]).collect();
            dc::triangulate_sorted(&sorted)
                .into_iter()
                .map(|t| [idx[t[0] as usize], idx[t[1] as usize], idx[t[2] as usize]])
                .collect()
        }
    };
    Ok(Triangulation {
        points: orig,
        input_to_vertex: map,
        triangles,
    })
}

/// One step of Bowyer–Watson for visualisation: the triangulation of the
/// first `k` points (in the given order) and the cavity that point `k` would
/// carve out of it (indices into the returned triangle list). Cavity
/// triangles outside the hull (ghosts) are not listed.
pub fn bowyer_watson_step(points: &[Point], k: usize) -> Result<(Vec<[usize; 3]>, Vec<usize>), Error> {
    let (pts, _) = dedup(&points[..(k + 1).min(points.len())])?;
    let mut mesh = Mesh::new(pts.clone());
    let n = pts.len();
    let last_is_new = k < points.len() && !points[..k].contains(&points[k]);
    let upto = if last_is_new { n - 1 } else { n };
    for i in 0..upto {
        mesh.insert(i as u32);
    }
    let mut tris = Vec::new();
    let mut slot = vec![usize::MAX; mesh.tris.len()];
    for t in mesh.real_triangles() {
        slot[t] = tris.len();
        let v = mesh.tris[t].v;
        tris.push([v[0] as usize, v[1] as usize, v[2] as usize]);
    }
    let mut cav = Vec::new();
    if last_is_new && mesh.dim2 {
        let p = pts[n - 1];
        let t = mesh.locate(p);
        let dup = mesh.tris[t as usize]
            .v
            .iter()
            .any(|&v| v != crate::mesh::GHOST && mesh.pts[v as usize] == p);
        if !dup {
            for c in mesh.cavity(&[t], p) {
                if !mesh.tris[c as usize].is_ghost() {
                    cav.push(slot[c as usize]);
                }
            }
        }
    }
    Ok((tris, cav))
}
