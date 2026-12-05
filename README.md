# Quillmesh

Quillmesh is a 2D Delaunay triangulation and quality mesh generator in Rust with no dependencies, in the spirit of Shewchuk's Triangle: exact adaptive predicates, two Delaunay algorithms, constrained Delaunay triangulation with holes, Ruppert refinement with a minimum-angle guarantee, and Voronoi diagrams.

[Open the live demo](https://videogameoutlaw.github.io/quillmesh/) (the library compiled to WebAssembly, drawn on a Canvas 2D board)

![The demo page: a lake with two islands refined to a 30 degree minimum angle](docs/page.png)

> Built by Claude Opus 5.5, published as an experiment.

## Features

- `orient2d` and `incircle` with Shewchuk's adaptive exact arithmetic: two-sum, two-product with Dekker splitting, fast-expansion-sum and scale-expansion with zero elimination, and the four stages A (filter), B, C and D (exact). Checked against an exact big-integer implementation in the repository.
- Delaunay triangulation by two independent algorithms that produce the same triangulation on general-position input:
  - incremental Bowyer–Watson on a triangle-adjacency structure with ghost triangles, visibility-walk point location and a BRIO insertion order with Hilbert-sorted rounds;
  - Guibas–Stolfi divide and conquer on a quad-edge structure.
- Duplicate points are merged (with an input-to-vertex map); fully collinear input gives no triangles but still a neighbour path (used by the Voronoi code).
- Tiny or huge coordinates (1e-300, 1e300, subnormals) are scaled by a power of two into the range where the predicates are exact, and the output comes back bit for bit; input whose own dynamic range is too wide is rejected with `Error::CoordinateRange`.
- Constrained Delaunay triangulation: segments are inserted by flipping the edges they cross and then restoring the Delaunay property by Lawson flips. A vertex lying exactly on a segment splits it, and collinear overlapping segments are merged; two segments that cross are rejected with an error naming both. The exterior and holes are removed by flood fill that stops at segments (`keep_convex_hull`, like Triangle's `-c`, keeps the hull).
- Delaunay refinement (Ruppert, with Shewchuk's improvements): encroached subsegments are split first, on concentric power-of-two shells around input vertices; bad triangles get Üngör's off-center (or the circumcenter); triangles whose short edge is opposite a small input angle are exempt from the angle bound (never from the area bound). Every split point lies exactly on its input segment whenever such a double exists near the intended spot, which is always the case in the tests' integer and binary-fraction inputs. Minimum angle (default 20.7°) and maximum area constraints; the result reports the achieved minimum and maximum angle, the minimum outside exempt corners, and counts.
- Voronoi cells as the dual of the Delaunay triangulation, clipped to a box.
- Triangle's `.node`, `.poly` and `.ele` formats (0- or 1-based) and SVG output.
- `quillmesh` CLI and a `bench` binary.
- A browser page (WebAssembly, hand-written JS glue): click to add points, drag to draw segments, switch between Delaunay, constrained, refined and Voronoi views, a minimum-angle slider, live statistics, and a step-through of Bowyer–Watson insertion that shades the cavity and draws the circumcircles that contain the new point.
- A planted-bug script with five realistic bugs that the tests catch.

## How it works

**Predicates.** A float is exact only up to rounding, so `orient2d` first computes the determinant in plain doubles together with a bound on its rounding error (stage A). Only when the bound does not settle the sign does it recompute: stage B evaluates the determinant of the rounded coordinate differences exactly as a floating-point expansion (a sum of non-overlapping doubles); stage C adds a first-order correction for the rounding of the differences; stage D adds every remaining term exactly. `incircle` follows the same pattern; its stage D multiplies out the exact two-term differences with a general expansion product. The arithmetic needs separate roundings of every `*` and `+`, so no fused multiply-add may appear: Rust never contracts on its own, and nothing here calls libm. The exact reference (`exact.rs`) writes every double as an integer times a power of two, scales a point set to a common exponent, and evaluates the determinants with a small signed big integer.

**Bowyer–Watson.** Each triangle stores its three vertices counterclockwise and its three neighbours. Every hull edge carries a ghost triangle whose third vertex is a point at infinity; a ghost's "circumcircle" is the open half-plane beyond its edge plus the open edge itself. To insert a point, a walk crosses any edge that has the point strictly on its outer side until it stops in a triangle containing the point (or in a ghost, if the point is outside the hull). The cavity is every triangle reachable from there whose circumcircle strictly contains the point; it is deleted and its boundary edges are joined to the new point. The first triangle is built as the fan from the first point off the line of the points seen so far. Points are inserted in BRIO order: shuffled, cut into rounds of doubling size, each round sorted along a Hilbert curve, so walks are short.

**Divide and conquer.** Points are sorted by x then y and split in half recursively. Each merge finds the lower common tangent of the two halves, then zips upward: the next cross edge goes to the left or right candidate, and candidates whose edge fails the incircle test are deleted first. Triangles are read back as counterclockwise 3-cycles of the quad-edge structure.

**Coordinate range.** The predicates are exact only while no intermediate product overflows or loses bits to underflow. `incircle` is degree 4 in the coordinate differences, so with the largest coordinate below 2^241 and every coordinate's lowest set bit at 2^-268 or above, every term stays representable (4 × -268 ≥ -1074). Multiplying all coordinates by a power of two is exact and changes no predicate sign, so input whose largest coordinate is outside 2^±100, or whose finest detail is below 2^-268, is scaled (preferably to put the largest coordinate near 1), meshed, and scaled back; the same check rejects Steiner points that would leave the safe range, which stops refinement from chasing a small angle down into underflow.

**Constrained triangulation.** A segment is located by turning around its first endpoint to the wedge that contains it and walking across the edges it crosses. Crossing edges are flipped when their quadrilateral is strictly convex and requeued otherwise (Sloan's method) until the segment is an edge; the new edges are then made locally Delaunay with Lawson flips that never flip a constrained edge. Triangles are marked as outside by a flood fill from the hull (across non-segment hull edges) and from each hole seed, never crossing a segment.

**Refinement.** Convex-hull edges become segments too, each with its own id, so a small angle between two hull edges is treated like one between two segments. A subsegment is encroached when a vertex lies strictly inside its diametral circle. Encroached subsegments are split first: at the midpoint, or, if exactly one end is an input vertex, at the power of two nearest half its length measured from that vertex, so splits on segments meeting at a sharp corner line up on shared circles. The split point must satisfy `orient2d == 0` against its subsegment: the code tries the parameter rounded to 32 to 48 bits (measured along the whole input segment, so bits do not pile up), or for a midpoint 1/2, 3/8, 5/8, 1/4 and 3/4 from either end. Since both ends are exactly on the input segment, by induction every split point is. If no candidate is exact the rounded point is used and counted in `RefineStats::inexact_splits`. A bad triangle (minimum angle below the bound, or area above the limit) proposes its off-center: the point on the bisector of its shortest edge that would make an isosceles triangle just better than the bound, or the circumcenter if that is closer. The point is located by a straight walk from the triangle; if the walk meets a segment, or the new point's cavity has a subsegment that the point would encroach, those subsegments are split instead and the triangle is retried. Cavities never cross segments. A triangle whose shortest edge joins two points on different segments (or hull edges) at equal distance, to 1e-6, from their shared input vertex is exempt from the angle bound: it is skinny because the input angle there is small. It is still split if it is larger than the area limit.

**Voronoi.** The cell of a site is the box clipped by the half-planes bounded by the bisectors to its Delaunay neighbours, each measured from the midpoint of the Delaunay edge (so sites far from the origin keep their precision). Cell corners away from the box are the circumcenters of the Delaunay triangles around the site; the tests check that.

## Correctness checks

- Adaptive predicates agree with the exact reference on random input, on Kettner et al.'s grid of 1-ulp steps near the line through (12, 12) and (24, 24) (the naive determinant gets more than 100 of the 4096 signs wrong), on collinear points perturbed by a few ulps, on exactly cocircular integer points perturbed by 1 ulp, and on nearly cocircular rounded circle points.
- Both Delaunay algorithms give identical canonical triangle sets on random input (up to 20 000 points) and match an O(n^4) brute force on 40 small inputs. Every triangle is counterclockwise and has an empty circumcircle against every point (exact incircle), V − E + T = 1, and the triangle areas add up exactly (big-integer arithmetic) to the convex hull's area. Cocircular and 1-ulp-perturbed grids, duplicates, collinear input and collinear prefixes are covered.
- Constrained meshes: every triangle counterclockwise, every boundary edge a segment, every unconstrained interior edge locally Delaunay (exact), V − E + F = 1 − holes, every input segment present as a chain of subsegments, and the area equal to the polygon area (exactly, by big integers, for a square with a hole).
- Refinement terminates on a suite of PSLGs (letters E and A, a lake with two islands, a 16-tooth gear with an axle hole, a 20 × 0.05 strip, a 5° wedge, and three segments with 5° angles in a box) and meets the bound everywhere outside the exempt corners, at 20.7° and (without the 5° inputs) at 30°; a maximum-area run keeps every triangle under the limit.
- Voronoi cells tile the box, contain their sites and the query points nearest to them, and have the Delaunay circumcenters as corners, also for sites at 1e8, -3e12, 1e-300 and 1e300.
- Random PSLGs (60 seeds: integer points with a duplicate, a random subset of their Delaunay edges as segments, random hole seeds, sometimes `-c`): the constrained mesh passes the exact checks, refinement to 25° with an area limit terminates with no skipped insertions, keeps the topology and area, and every subsegment vertex is exactly on its input segment (exact orientation test).
- `tests/regressions.rs` holds one test per bug found in review, each confirmed to fail with its fix removed: 1e-300 input gave no triangles and 1e300 panicked, and detail at 1e-90 next to coordinates of 1 underflowed; a NaN hole seed removed the whole domain; a point set with a 2.9° hull angle refined until the Steiner limit and ended non-Delaunay after underflow; shell split points sat off slanted segments; small-angle-exempt triangles ignored the area limit; Voronoi cells at 1e8 covered six times the box; a `.poly` header count was used as an allocation size; nonsense refine options ran to the Steiner limit. A unit test in `main.rs` covers the CLI output prefix, which turned `../data/points` into `.`.
- `scripts/planted-bugs.sh` rebuilds with each of five bugs and checks that the tests fail: incircle sign not flipped for clockwise triangles, the adaptive stages skipped, encroachment tested with the closed instead of the open diametral circle, the hole flood fill crossing segments, and duplicate points inserted (zero-area triangles). Last run, each was caught by named tests: `incircle_cw_sign` only by `many_random_segments_without_crossings` (the clockwise case is used only by the Lawson flips after segment insertion); `skip_adaptive` by the predicate tests and `fan_of_twelve_segments_three_degrees_apart_terminates`; `closed_diametral` only by `right_angle_on_a_diametral_circle_does_not_encroach`; `flood_crosses_segments` by `square_with_hole_area_is_exact`, `cdt_of_suite_is_valid_and_exact` and seven others; `duplicate_zero_area` by `duplicates_are_merged` and `random_pslgs_give_exact_constrained_meshes_and_refine`.

## Performance

Measured with `cargo run --release --bin bench` on a Mac Pro 6,1 (Xeon E5-1680 v2, x86-64) that was busy with other work at the time (load average 3 to 7), so treat these as rough. A profile (macOS `sample`) showed that the BRIO order recomputed each point's Hilbert index at every comparison of its sort (37% of incremental time); keys are now computed once. Small-cavity linking now scans instead of sorting, scratch buffers are reused, and index sorts are unstable (ties are broken explicitly, so the output is unchanged).

| Task | Before review | After |
| --- | --- | --- |
| Incremental Delaunay, 1 000 000 uniform random points | 4.9 s | 2.1 to 2.2 s (0.46 M points/s) |
| Divide and conquer, same points | 3.7 s | 3.7 to 3.9 s (unchanged) |
| Refine each suite shape at 20.7° or 30° | 0.1 to 3.6 ms | 0.1 to 4.4 ms (23 to 768 triangles; noise) |
| Refine the lake with a 0.0005 area limit | 855 000 triangles in 1.7 s | 855 000 triangles in 1.4 s |

Both Delaunay rows include the duplicate check (a sort). Divide and conquer cuts only vertically; Triangle's alternating cuts and its other tuning are not implemented, and Triangle remains faster per point.

## Usage

```sh
cargo build --release
./target/release/quillmesh triangulate examples/letter-a.poly --svg a.svg
./target/release/quillmesh refine examples/lake.poly -q30 -a0.01 --svg lake.svg
./target/release/quillmesh voronoi points.node --svg voronoi.svg
```

Each command writes `PREFIX.1.node` and `PREFIX.1.ele` (Triangle's numbering from 1). `-c` keeps the whole convex hull, `--dc` selects divide and conquer.

As a library:

```rust
use quillmesh::{Algorithm, Point, Pslg, RefineOptions, refine, triangulate};

let pts = vec![Point::new(0.0, 0.0), Point::new(1.0, 0.0), Point::new(0.0, 1.0), Point::new(1.0, 1.0)];
let t = triangulate(&pts, Algorithm::Incremental)?;
let pslg = Pslg { points: pts, segments: vec![[0, 1], [1, 3], [3, 2], [2, 0]], ..Default::default() };
let (mesh, stats) = refine::refine(&pslg, RefineOptions { min_angle: 30.0, ..Default::default() })?;
println!("{} triangles, min angle {:.2}", stats.triangles, stats.min_angle);
```

## Run the tests

```sh
cargo test
cargo clippy --all-targets -- -D warnings
sh scripts/planted-bugs.sh
sh web/build.sh                  # WebAssembly module into web/dist/
node web/tests/check.mjs         # needs the playwright package and Chromium
```

The toolchain is pinned to Rust 1.94.0 in `rust-toolchain.toml`.

## Limitations

- Coordinates whose own dynamic range is too wide (more than 508 binary places between the largest coordinate's highest set bit and the lowest set bit of any coordinate, for example 1 next to 1e-200) are rejected with `Error::CoordinateRange`; no scaling can make the predicates exact for them. Refinement skips Steiner points that would fall outside that range and counts them in `RefineStats::skipped`.
- Split points lie exactly on their input segment only when a nearby double does. For segments with arbitrary 53-bit endpoints none may exist; then the point is rounded, sits a rounding error off the segment, and is counted in `RefineStats::inexact_splits`. The final mesh is still constrained Delaunay with respect to its own subsegments.
- Crossing segments are rejected with `Error::SegmentsCross`, not split: their intersection is rarely representable, so splitting would bend both segments.
- Where collinear segments overlap, the shared pieces are labelled with the lower segment index only.
- The small-angle exemption recognises a skinny triangle whose shortest edge joins two points at equal distance from a vertex shared by two segments or hull edges. Other small-angle features (a segment ending very close to another, or a vertex just off a segment) are handled by ordinary refinement, which terminates but may add many points; the Steiner point limit (default one million) is the backstop. Tests cover a 2.9° hull angle, 5° wedges, and a fan of 12 segments 3° apart at 20.7° and 30°.
- Refinement never removes points; if a cavity is numerically not star-shaped the insertion is skipped and counted in `RefineStats::skipped`.
- No regional attributes (the `.poly` region section is ignored), no triangle neighbours output (`.neigh`) and no `.edge` files.
- On cocircular input the two Delaunay algorithms may pick different, equally valid diagonals.
- Divide and conquer is not tuned (see Performance).

## License

MIT. See [LICENSE](LICENSE).
