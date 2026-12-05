//! WebAssembly exports for the demo page. Plain C ABI, no bindings generator:
//! the page writes input into a buffer, calls `qm_run` or `qm_step`, then reads
//! the output buffers through `qm_ptr` / `qm_len`.

use quillmesh::cdt::{Pslg, triangulate_pslg};
use quillmesh::delaunay::bowyer_watson_step;
use quillmesh::voronoi::{BBox, cells};
use quillmesh::{Algorithm, Point, RefineOptions, refine, triangulate};
use std::sync::Mutex;

#[derive(Default)]
struct State {
    input: Vec<f64>,
    pts: Vec<f64>,
    tris: Vec<u32>,
    segs: Vec<u32>,
    cells: Vec<f64>,
    cell_len: Vec<u32>,
    cavity: Vec<u32>,
    stats: Vec<f64>,
    error: Vec<u8>,
}

static STATE: Mutex<Option<State>> = Mutex::new(None);

fn with<R>(f: impl FnOnce(&mut State) -> R) -> R {
    let mut g = STATE.lock().unwrap();
    f(g.get_or_insert_with(State::default))
}

/// Reserves the input buffer: `2 * npts` coordinates, then `2 * nsegs` endpoint
/// indices, then `2 * nholes` hole coordinates, all as f64.
#[unsafe(no_mangle)]
pub extern "C" fn qm_input(len: u32) -> *mut f64 {
    with(|s| {
        s.input = vec![0.0; len as usize];
        s.input.as_mut_ptr()
    })
}

fn read(s: &State, npts: usize, nsegs: usize, nholes: usize) -> Pslg {
    let i = &s.input;
    let points = (0..npts).map(|k| Point::new(i[2 * k], i[2 * k + 1])).collect();
    let o = 2 * npts;
    let segments = (0..nsegs)
        .map(|k| [i[o + 2 * k] as usize, i[o + 2 * k + 1] as usize])
        .collect();
    let o = o + 2 * nsegs;
    let holes = (0..nholes)
        .map(|k| Point::new(i[o + 2 * k], i[o + 2 * k + 1]))
        .collect();
    // Hand-drawn input has no holes: keep the convex hull so a lone segment
    // does not make the exterior flood fill remove everything.
    let keep_convex_hull = nholes == 0;
    Pslg {
        points,
        segments,
        holes,
        keep_convex_hull,
    }
}

fn clear(s: &mut State) {
    s.pts.clear();
    s.tris.clear();
    s.segs.clear();
    s.cells.clear();
    s.cell_len.clear();
    s.cavity.clear();
    s.stats = vec![0.0; 8];
    s.error.clear();
}

fn put_points(s: &mut State, pts: &[Point]) {
    s.pts = pts.iter().flat_map(|p| [p.x, p.y]).collect();
}

fn put_tris(s: &mut State, tris: &[[usize; 3]]) {
    s.tris = tris.iter().flat_map(|t| t.map(|v| v as u32)).collect();
}

/// Mode 0: Delaunay, 1: constrained Delaunay, 2: refined, 3: Voronoi.
/// Returns 0 on success, 1 on error (message via `qm_ptr(8)`).
/// Stats: [triangles, vertices, steiner, min angle, max angle, exempt, segment splits, hit limit].
#[unsafe(no_mangle)]
pub extern "C" fn qm_run(
    mode: u32,
    npts: u32,
    nsegs: u32,
    nholes: u32,
    min_angle: f64,
    max_area: f64,
) -> i32 {
    with(|s| {
        clear(s);
        let g = read(s, npts as usize, nsegs as usize, nholes as usize);
        let result: Result<(), quillmesh::Error> = (|| {
            match mode {
                0 | 3 => {
                    let t = triangulate(&g.points, Algorithm::Incremental)?;
                    put_points(s, &t.points);
                    put_tris(s, &t.triangles);
                    s.stats[0] = t.triangles.len() as f64;
                    s.stats[1] = t.points.len() as f64;
                    if mode == 3 && !t.points.is_empty() {
                        let bb = BBox {
                            min: Point::new(0.0, 0.0),
                            max: Point::new(1.0, 1.0),
                        };
                        for c in cells(&t, bb) {
                            s.cell_len.push(c.len() as u32);
                            s.cells.extend(c.iter().flat_map(|p| [p.x, p.y]));
                        }
                    }
                }
                1 => {
                    let m = triangulate_pslg(&g)?;
                    put_points(s, &m.points);
                    put_tris(s, &m.triangles);
                    s.segs = m
                        .subsegments
                        .iter()
                        .flat_map(|(e, _)| [e[0] as u32, e[1] as u32])
                        .collect();
                    s.stats[0] = m.triangles.len() as f64;
                    s.stats[1] = m.points.len() as f64;
                }
                _ => {
                    let opts = RefineOptions {
                        min_angle,
                        max_area: if max_area > 0.0 { Some(max_area) } else { None },
                        max_steiner: 60_000,
                    };
                    let (m, st) = refine::refine(&g, opts)?;
                    put_points(s, &m.points);
                    put_tris(s, &m.triangles);
                    // Hull edges that refinement treated as segments are not drawn.
                    s.segs = m
                        .subsegments
                        .iter()
                        .filter(|(_, seg)| seg.is_some())
                        .flat_map(|(e, _)| [e[0] as u32, e[1] as u32])
                        .collect();
                    s.stats = vec![
                        st.triangles as f64,
                        st.vertices as f64,
                        st.steiner_points as f64,
                        st.min_angle,
                        st.max_angle,
                        st.exempt_triangles as f64,
                        st.segment_splits as f64,
                        st.hit_limit as u8 as f64,
                    ];
                }
            }
            Ok(())
        })();
        match result {
            Ok(()) => 0,
            Err(e) => {
                s.error = e.to_string().into_bytes();
                1
            }
        }
    })
}

/// Bowyer–Watson step `k`: triangulation of the first `k` points (input order)
/// and the cavity point `k` would carve (indices into the triangles).
#[unsafe(no_mangle)]
pub extern "C" fn qm_step(npts: u32, k: u32) -> i32 {
    with(|s| {
        clear(s);
        let g = read(s, npts as usize, 0, 0);
        match bowyer_watson_step(&g.points, k as usize) {
            Ok((tris, cav)) => {
                put_points(s, &g.points);
                put_tris(s, &tris);
                s.cavity = cav.into_iter().map(|c| c as u32).collect();
                s.stats[0] = tris.len() as f64;
                0
            }
            Err(e) => {
                s.error = e.to_string().into_bytes();
                1
            }
        }
    })
}

/// 0 points (f64), 1 triangles (u32), 2 segments (u32), 3 cells (f64),
/// 4 cell lengths (u32), 5 cavity (u32), 6 stats (f64), 8 error (utf-8).
#[unsafe(no_mangle)]
pub extern "C" fn qm_ptr(which: u32) -> *const u8 {
    with(|s| match which {
        0 => s.pts.as_ptr() as *const u8,
        1 => s.tris.as_ptr() as *const u8,
        2 => s.segs.as_ptr() as *const u8,
        3 => s.cells.as_ptr() as *const u8,
        4 => s.cell_len.as_ptr() as *const u8,
        5 => s.cavity.as_ptr() as *const u8,
        6 => s.stats.as_ptr() as *const u8,
        _ => s.error.as_ptr(),
    })
}

/// Number of elements in buffer `which` (see `qm_ptr`).
#[unsafe(no_mangle)]
pub extern "C" fn qm_len(which: u32) -> u32 {
    with(|s| match which {
        0 => s.pts.len(),
        1 => s.tris.len(),
        2 => s.segs.len(),
        3 => s.cells.len(),
        4 => s.cell_len.len(),
        5 => s.cavity.len(),
        6 => s.stats.len(),
        _ => s.error.len(),
    }) as u32
}
