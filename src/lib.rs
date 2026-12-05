//! Quillmesh: 2D Delaunay triangulation, constrained Delaunay triangulation,
//! Delaunay refinement and Voronoi diagrams, with exact adaptive predicates.

pub mod cdt;
mod dc;
pub mod delaunay;
pub mod detmath;
pub mod exact;
pub mod io;
mod mesh;
pub mod order;
pub mod predicates;
pub mod refine;
mod scale;
pub mod voronoi;

pub use cdt::{Pslg, TriMesh};
pub use delaunay::{Algorithm, Triangulation, triangulate};
pub use refine::{RefineOptions, RefineStats};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

impl Point {
    pub fn new(x: f64, y: f64) -> Point {
        Point { x, y }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// Input point with a NaN or infinite coordinate.
    NonFinite(usize),
    /// Segment refers to a point that does not exist.
    BadSegment(usize),
    /// Two input segments cross at a point that is not a vertex of both.
    SegmentsCross(usize, usize),
    /// A file could not be parsed.
    Parse { line: usize, message: String },
    /// Hole seed with a NaN or infinite coordinate.
    NonFiniteHole(usize),
    /// The coordinates span too many powers of two for exact predicates (for
    /// example 1 next to 1e-200); scaling cannot fix that.
    CoordinateRange,
    /// A refinement option is out of range.
    BadOption(&'static str),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::NonFinite(i) => write!(f, "point {i} has a non-finite coordinate"),
            Error::BadSegment(i) => write!(f, "segment {i} refers to a missing point"),
            Error::SegmentsCross(a, b) => write!(
                f,
                "segment {a} crosses segment {b}; add their intersection point as a vertex and split both"
            ),
            Error::Parse { line, message } => write!(f, "line {line}: {message}"),
            Error::NonFiniteHole(i) => write!(f, "hole {i} has a non-finite coordinate"),
            Error::CoordinateRange => write!(
                f,
                "coordinates span too wide a range for exact predicates: more than 508 binary places lie between the largest coordinate and the smallest nonzero detail (for example 1 next to 1e-200)"
            ),
            Error::BadOption(m) => write!(f, "{m}"),
        }
    }
}

impl std::error::Error for Error {}
