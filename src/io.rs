//! Triangle's file formats (.node, .poly, .ele) and SVG output.

use crate::cdt::{Pslg, TriMesh};
use crate::{Error, Point};
use std::fmt::Write;

/// Meaningful lines of a Triangle file: comments (`#`) and blank lines removed.
fn lines(text: &str) -> impl Iterator<Item = (usize, Vec<&str>)> {
    text.lines().enumerate().filter_map(|(i, l)| {
        let l = l.split('#').next().unwrap_or("");
        let toks: Vec<&str> = l.split_whitespace().collect();
        if toks.is_empty() {
            None
        } else {
            Some((i + 1, toks))
        }
    })
}

fn num<T: std::str::FromStr>(tok: Option<&&str>, line: usize, what: &str) -> Result<T, Error> {
    tok.and_then(|t| t.parse().ok()).ok_or_else(|| Error::Parse {
        line,
        message: format!("expected {what}"),
    })
}

type Lines<'a> = std::iter::Peekable<Box<dyn Iterator<Item = (usize, Vec<&'a str>)> + 'a>>;

/// Reads a vertex section. Returns the points and the index of the first vertex
/// (Triangle files may number from 0 or from 1).
fn read_vertices(it: &mut Lines<'_>) -> Result<(Vec<Point>, usize), Error> {
    let Some((ln, head)) = it.next() else {
        return Err(Error::Parse {
            line: 0,
            message: "empty file".into(),
        });
    };
    let n: usize = num(head.first(), ln, "vertex count")?;
    let dim: usize = if head.len() > 1 {
        num(head.get(1), ln, "dimension")?
    } else {
        2
    };
    if n > 0 && dim != 2 {
        return Err(Error::Parse {
            line: ln,
            message: "only 2D files are supported".into(),
        });
    }
    // The count comes from the file: do not let a bogus header reserve
    // gigabytes before the (missing) lines are noticed.
    let mut pts = Vec::with_capacity(n.min(1 << 16));
    let mut base = 0;
    for k in 0..n {
        let Some((ln, t)) = it.next() else {
            return Err(Error::Parse {
                line: ln,
                message: format!("missing vertex {k}"),
            });
        };
        let id: usize = num(t.first(), ln, "vertex number")?;
        if k == 0 {
            base = id;
        }
        let x: f64 = num(t.get(1), ln, "x coordinate")?;
        let y: f64 = num(t.get(2), ln, "y coordinate")?;
        pts.push(Point::new(x, y));
    }
    Ok((pts, base))
}

/// Parses a .node file.
pub fn parse_node(text: &str) -> Result<(Vec<Point>, usize), Error> {
    let boxed: Box<dyn Iterator<Item = _>> = Box::new(lines(text));
    read_vertices(&mut boxed.peekable())
}

/// Parses a .poly file. If its vertex section is empty, the vertices come from
/// `node` (the contents of the matching .node file).
pub fn parse_poly(text: &str, node: Option<&str>) -> Result<Pslg, Error> {
    let boxed: Box<dyn Iterator<Item = _>> = Box::new(lines(text));
    let mut it = boxed.peekable();
    let (mut points, mut base) = read_vertices(&mut it)?;
    if points.is_empty() {
        match node {
            Some(n) => (points, base) = parse_node(n)?,
            None => {
                return Err(Error::Parse {
                    line: 1,
                    message: "no vertices and no .node file".into(),
                });
            }
        }
    }
    let mut segments = Vec::new();
    if let Some((ln, head)) = it.next() {
        let m: usize = num(head.first(), ln, "segment count")?;
        for _ in 0..m {
            let Some((ln, t)) = it.next() else {
                return Err(Error::Parse {
                    line: ln,
                    message: "missing segment".into(),
                });
            };
            let a: usize = num(t.get(1), ln, "segment endpoint")?;
            let b: usize = num(t.get(2), ln, "segment endpoint")?;
            if a < base || b < base || a - base >= points.len() || b - base >= points.len() {
                return Err(Error::Parse {
                    line: ln,
                    message: "segment endpoint out of range".into(),
                });
            }
            segments.push([a - base, b - base]);
        }
    }
    let mut holes = Vec::new();
    if let Some((ln, head)) = it.next() {
        let h: usize = num(head.first(), ln, "hole count")?;
        for _ in 0..h {
            let Some((ln, t)) = it.next() else {
                return Err(Error::Parse {
                    line: ln,
                    message: "missing hole".into(),
                });
            };
            holes.push(Point::new(
                num(t.get(1), ln, "hole x")?,
                num(t.get(2), ln, "hole y")?,
            ));
        }
    }
    Ok(Pslg {
        points,
        segments,
        holes,
        keep_convex_hull: false,
    })
}

/// Writes a .node file (numbered from 1, Triangle's default).
pub fn write_node(pts: &[Point]) -> String {
    let mut s = format!("{} 2 0 0\n", pts.len());
    for (i, p) in pts.iter().enumerate() {
        let _ = writeln!(s, "{} {:?} {:?}", i + 1, p.x, p.y);
    }
    s
}

/// Writes an .ele file (numbered from 1).
pub fn write_ele(tris: &[[usize; 3]]) -> String {
    let mut s = format!("{} 3 0\n", tris.len());
    for (i, t) in tris.iter().enumerate() {
        let _ = writeln!(s, "{} {} {} {}", i + 1, t[0] + 1, t[1] + 1, t[2] + 1);
    }
    s
}

/// Writes a .poly file with the mesh vertices and its constrained edges.
pub fn write_poly(mesh: &TriMesh) -> String {
    let mut s = write_node(&mesh.points);
    let _ = writeln!(s, "{} 0", mesh.subsegments.len());
    for (i, (e, _)) in mesh.subsegments.iter().enumerate() {
        let _ = writeln!(s, "{} {} {}", i + 1, e[0] + 1, e[1] + 1);
    }
    s.push_str("0\n");
    s
}

/// SVG drawing: triangles, constrained edges (thick), optional Voronoi cells.
pub fn svg(points: &[Point], tris: &[[usize; 3]], segs: &[[usize; 2]], cells: &[Vec<Point>]) -> String {
    let mut all: Vec<Point> = points.to_vec();
    all.extend(cells.iter().flatten());
    let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    for p in &all {
        x0 = x0.min(p.x);
        y0 = y0.min(p.y);
        x1 = x1.max(p.x);
        y1 = y1.max(p.y);
    }
    if all.is_empty() {
        (x0, y0, x1, y1) = (0.0, 0.0, 1.0, 1.0);
    }
    let size = 800.0;
    let span = (x1 - x0).max(y1 - y0).max(1e-12);
    let k = (size - 20.0) / span;
    let tx = |p: Point| (10.0 + (p.x - x0) * k, size - 10.0 - (p.y - y0) * k);
    let mut s = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {size} {size}\" width=\"{size}\" height=\"{size}\">\n<rect width=\"100%\" height=\"100%\" fill=\"#fbfaf6\"/>\n"
    );
    for c in cells {
        if c.is_empty() {
            continue;
        }
        let pts: Vec<String> = c
            .iter()
            .map(|&p| tx(p))
            .map(|(x, y)| format!("{x:.2},{y:.2}"))
            .collect();
        let _ = writeln!(
            s,
            "<polygon points=\"{}\" fill=\"none\" stroke=\"#c2410c\" stroke-width=\"1\"/>",
            pts.join(" ")
        );
    }
    for t in tris {
        let pts: Vec<String> = t
            .iter()
            .map(|&i| tx(points[i]))
            .map(|(x, y)| format!("{x:.2},{y:.2}"))
            .collect();
        let _ = writeln!(
            s,
            "<polygon points=\"{}\" fill=\"#dbe7f3\" stroke=\"#1e3a5f\" stroke-width=\"0.6\"/>",
            pts.join(" ")
        );
    }
    for e in segs {
        let (a, b) = (tx(points[e[0]]), tx(points[e[1]]));
        let _ = writeln!(
            s,
            "<line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#111\" stroke-width=\"2\"/>",
            a.0, a.1, b.0, b.1
        );
    }
    s.push_str("</svg>\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poly_round_trip_with_one_based_indices() {
        let text = "# square with a hole\n4 2 0 1\n1 0 0 1\n2 1 0 1\n3 1 1 1\n4 0 1 1\n4 1\n1 1 2\n2 2 3\n3 3 4 5\n4 4 1\n1\n1 0.5 0.5\n";
        let p = parse_poly(text, None).unwrap();
        assert_eq!(p.points.len(), 4);
        assert_eq!(p.segments, vec![[0, 1], [1, 2], [2, 3], [3, 0]]);
        assert_eq!(p.holes, vec![Point::new(0.5, 0.5)]);
        let bad = "2 2 0 0\n0 0 0\n1 1 x\n";
        assert!(matches!(parse_node(bad), Err(Error::Parse { line: 3, .. })));
    }
}
