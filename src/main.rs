//! Command-line front end, in the style of Shewchuk's Triangle.

use quillmesh::cdt::{Pslg, triangulate_pslg};
use quillmesh::voronoi::{BBox, cells};
use quillmesh::{Algorithm, RefineOptions, io, refine, triangulate};
use std::process::ExitCode;
use std::time::Instant;

const USAGE: &str = "usage: quillmesh triangulate|refine|voronoi FILE.poly|FILE.node [options]
  -q[ANGLE]   minimum angle for refine (default 20.7 degrees)
  -a[AREA]    maximum triangle area for refine
  -c          keep the whole convex hull (do not remove the exterior)
  --dc        divide and conquer instead of incremental (triangulate, voronoi)
  -o PREFIX   output prefix (default: input path without extension); writes PREFIX.1.node/.1.ele
  --svg FILE  also write an SVG picture";

fn load(path: &str) -> Result<Pslg, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    if path.ends_with(".poly") {
        let node_path = format!("{}.node", path.trim_end_matches(".poly"));
        let node = std::fs::read_to_string(&node_path).ok();
        io::parse_poly(&text, node.as_deref()).map_err(|e| format!("{path}: {e}"))
    } else {
        let (points, _) = io::parse_node(&text).map_err(|e| format!("{path}: {e}"))?;
        Ok(Pslg {
            points,
            ..Default::default()
        })
    }
}

/// The input path without its extension. Only a dot in the file name counts:
/// `../data/points` keeps its directories (it used to become `.`).
fn default_prefix(file: &str) -> String {
    std::path::Path::new(file)
        .with_extension("")
        .to_string_lossy()
        .into_owned()
}

fn run(args: &[String]) -> Result<(), String> {
    let (cmd, file) = match args {
        [c, f, ..] => (c.as_str(), f.as_str()),
        _ => return Err(USAGE.into()),
    };
    let mut opts = RefineOptions::default();
    let mut algo = Algorithm::Incremental;
    let mut prefix = default_prefix(file);
    let mut svg_path = None;
    let mut keep_hull = false;
    let mut it = args[2..].iter();
    while let Some(a) = it.next() {
        if let Some(v) = a.strip_prefix("-q") {
            if !v.is_empty() {
                opts.min_angle = v.parse().map_err(|_| format!("bad angle {v}"))?;
            }
        } else if let Some(v) = a.strip_prefix("-a") {
            opts.max_area = Some(v.parse().map_err(|_| format!("bad area {v}"))?);
        } else if a == "-c" {
            keep_hull = true;
        } else if a == "--dc" {
            algo = Algorithm::DivideAndConquer;
        } else if a == "-o" {
            prefix = it.next().ok_or("-o needs a prefix")?.clone();
        } else if a == "--svg" {
            svg_path = Some(it.next().ok_or("--svg needs a file name")?.clone());
        } else {
            return Err(format!("unknown option {a}\n{USAGE}"));
        }
    }
    let mut pslg = load(file)?;
    pslg.keep_convex_hull = keep_hull;
    let start = Instant::now();
    let (points, tris, segs, vcells) = match cmd {
        "triangulate" if !pslg.segments.is_empty() => {
            let m = triangulate_pslg(&pslg).map_err(|e| e.to_string())?;
            let segs = m.subsegments.iter().map(|s| s.0).collect();
            (m.points, m.triangles, segs, Vec::new())
        }
        "triangulate" => {
            let t = triangulate(&pslg.points, algo).map_err(|e| e.to_string())?;
            (t.points, t.triangles, Vec::new(), Vec::new())
        }
        "refine" => {
            let (m, s) = refine::refine(&pslg, opts).map_err(|e| e.to_string())?;
            println!(
                "refined: {} vertices ({} Steiner, {} on segments), {} triangles",
                s.vertices, s.steiner_points, s.segment_splits, s.triangles
            );
            println!(
                "angles: min {:.3} deg, max {:.3} deg; bound {} deg; min outside small-input-angle corners {:.3} deg ({} exempt)",
                s.min_angle, s.max_angle, opts.min_angle, s.min_angle_non_exempt, s.exempt_triangles
            );
            if s.hit_limit {
                println!("warning: stopped at the Steiner point limit");
            }
            let segs = m.subsegments.iter().map(|s| s.0).collect();
            (m.points, m.triangles, segs, Vec::new())
        }
        "voronoi" => {
            let t = triangulate(&pslg.points, algo).map_err(|e| e.to_string())?;
            let c = cells(&t, BBox::around(&t.points, 0.1));
            (t.points, t.triangles, Vec::new(), c)
        }
        _ => return Err(USAGE.into()),
    };
    let ms = start.elapsed().as_secs_f64() * 1e3;
    println!("{} points, {} triangles in {ms:.1} ms", points.len(), tris.len());
    let w = |p: String, s: String| std::fs::write(&p, s).map_err(|e| format!("{p}: {e}"));
    w(format!("{prefix}.1.node"), io::write_node(&points))?;
    w(format!("{prefix}.1.ele"), io::write_ele(&tris))?;
    if let Some(p) = svg_path {
        w(p, io::svg(&points, &tris, &segs, &vcells))?;
    }
    Ok(())
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::default_prefix;

    #[test]
    fn prefix_strips_only_the_file_extension() {
        assert_eq!(default_prefix("examples/lake.poly"), "examples/lake");
        assert_eq!(default_prefix("../data/points"), "../data/points");
        assert_eq!(default_prefix("./v1.2/box.node"), "./v1.2/box");
        assert_eq!(default_prefix("box"), "box");
    }
}
