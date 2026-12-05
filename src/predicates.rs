//! Robust geometric predicates after Shewchuk, "Adaptive Precision Floating-Point
//! Arithmetic and Fast Robust Geometric Predicates" (1997).
//!
//! `orient2d` and `incircle` return a value whose sign is always exact. They try a
//! cheap floating-point estimate first (stage A) and fall back to progressively
//! more precise stages (B, C) only when an error bound says the sign is uncertain;
//! stage D computes the determinant exactly with expansion arithmetic.
//!
//! Everything here uses plain IEEE-754 `+ - *` on `f64`. Rust never contracts
//! `a * b + c` into a fused multiply-add on its own, so the error-free
//! transformations below (which rely on separate roundings) are valid on every
//! platform with SSE2-style doubles (x86-64, aarch64, wasm32).

use crate::Point;

const EPSILON: f64 = 1.1102230246251565e-16; // 2^-53
const SPLITTER: f64 = 134217729.0; // 2^27 + 1
const RESULT_ERRBOUND: f64 = (3.0 + 8.0 * EPSILON) * EPSILON;
const CCW_ERRBOUND_A: f64 = (3.0 + 16.0 * EPSILON) * EPSILON;
const CCW_ERRBOUND_B: f64 = (2.0 + 12.0 * EPSILON) * EPSILON;
const CCW_ERRBOUND_C: f64 = (9.0 + 64.0 * EPSILON) * EPSILON * EPSILON;
const ICC_ERRBOUND_A: f64 = (10.0 + 96.0 * EPSILON) * EPSILON;
const ICC_ERRBOUND_B: f64 = (4.0 + 48.0 * EPSILON) * EPSILON;
const ICC_ERRBOUND_C: f64 = (44.0 + 576.0 * EPSILON) * EPSILON * EPSILON;

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let bv = x - a;
    let av = x - bv;
    (x, (a - av) + (b - bv))
}

#[inline]
fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    (x, b - (x - a))
}

#[inline]
fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let x = a - b;
    (x, two_diff_tail(a, b, x))
}

#[inline]
fn two_diff_tail(a: f64, b: f64, x: f64) -> f64 {
    let bv = a - x;
    let av = x + bv;
    (a - av) + (bv - b)
}

#[inline]
fn split(a: f64) -> (f64, f64) {
    let c = SPLITTER * a;
    let hi = c - (c - a);
    (hi, a - hi)
}

#[inline]
fn two_product_presplit(a: f64, b: f64, bhi: f64, blo: f64) -> (f64, f64) {
    let x = a * b;
    let (ahi, alo) = split(a);
    let err1 = x - ahi * bhi;
    let err2 = err1 - alo * bhi;
    let err3 = err2 - ahi * blo;
    (x, alo * blo - err3)
}

#[inline]
fn two_product(a: f64, b: f64) -> (f64, f64) {
    let (bhi, blo) = split(b);
    two_product_presplit(a, b, bhi, blo)
}

/// `(a1 + a0) - (b1 + b0)` as a four-component expansion, smallest first.
#[inline]
fn two_two_diff(a1: f64, a0: f64, b1: f64, b0: f64) -> [f64; 4] {
    let (i, x0) = two_diff(a0, b0);
    let (j, z0) = two_sum(a1, i);
    let (i2, x1) = two_diff(z0, b1);
    let (x3, x2) = two_sum(j, i2);
    [x0, x1, x2, x3]
}

/// Sum of two nonoverlapping expansions (Shewchuk's FAST-EXPANSION-SUM with
/// zero elimination). Components are stored smallest magnitude first.
pub fn fast_expansion_sum(e: &[f64], f: &[f64], h: &mut Vec<f64>) {
    h.clear();
    if e.is_empty() || f.is_empty() {
        h.extend_from_slice(if e.is_empty() { f } else { e });
        return;
    }
    let (mut ei, mut fi) = (0, 0);
    let mut q;
    if (f[0] > e[0]) == (f[0] > -e[0]) {
        q = e[0];
        ei += 1;
    } else {
        q = f[0];
        fi += 1;
    }
    if ei < e.len() && fi < f.len() {
        let (qn, hh) = if (f[fi] > e[ei]) == (f[fi] > -e[ei]) {
            ei += 1;
            fast_two_sum(e[ei - 1], q)
        } else {
            fi += 1;
            fast_two_sum(f[fi - 1], q)
        };
        q = qn;
        if hh != 0.0 {
            h.push(hh);
        }
        while ei < e.len() && fi < f.len() {
            let (qn, hh) = if (f[fi] > e[ei]) == (f[fi] > -e[ei]) {
                ei += 1;
                two_sum(q, e[ei - 1])
            } else {
                fi += 1;
                two_sum(q, f[fi - 1])
            };
            q = qn;
            if hh != 0.0 {
                h.push(hh);
            }
        }
    }
    for &x in e[ei..].iter().chain(f[fi..].iter()) {
        let (qn, hh) = two_sum(q, x);
        q = qn;
        if hh != 0.0 {
            h.push(hh);
        }
    }
    if q != 0.0 || h.is_empty() {
        h.push(q);
    }
}

/// Expansion times a double (SCALE-EXPANSION with zero elimination).
pub fn scale_expansion(e: &[f64], b: f64, h: &mut Vec<f64>) {
    h.clear();
    let (bhi, blo) = split(b);
    let (mut q, hh) = two_product_presplit(e[0], b, bhi, blo);
    if hh != 0.0 {
        h.push(hh);
    }
    for &x in &e[1..] {
        let (p1, p0) = two_product_presplit(x, b, bhi, blo);
        let (sum, hh) = two_sum(q, p0);
        if hh != 0.0 {
            h.push(hh);
        }
        let (qn, hh) = fast_two_sum(p1, sum);
        q = qn;
        if hh != 0.0 {
            h.push(hh);
        }
    }
    if q != 0.0 || h.is_empty() {
        h.push(q);
    }
}

fn estimate(e: &[f64]) -> f64 {
    e.iter().sum()
}

/// Exact product of two expansions, as a sum of scaled copies.
fn expansion_product(e: &[f64], f: &[f64]) -> Vec<f64> {
    let mut acc = vec![0.0];
    let (mut scaled, mut next) = (Vec::new(), Vec::new());
    for &fi in f {
        scale_expansion(e, fi, &mut scaled);
        fast_expansion_sum(&acc, &scaled, &mut next);
        std::mem::swap(&mut acc, &mut next);
    }
    acc
}

fn expansion_add(e: &[f64], f: &[f64]) -> Vec<f64> {
    let mut h = Vec::new();
    fast_expansion_sum(e, f, &mut h);
    h
}

fn negate(e: &[f64]) -> Vec<f64> {
    e.iter().map(|x| -x).collect()
}

/// Twice the signed area of triangle `abc`: positive when `a, b, c` turn
/// counterclockwise, negative when clockwise, zero when collinear. The sign is exact.
pub fn orient2d(a: Point, b: Point, c: Point) -> f64 {
    let detleft = (a.x - c.x) * (b.y - c.y);
    let detright = (a.y - c.y) * (b.x - c.x);
    let det = detleft - detright;
    let detsum = if detleft > 0.0 {
        if detright <= 0.0 {
            return det;
        }
        detleft + detright
    } else if detleft < 0.0 {
        if detright >= 0.0 {
            return det;
        }
        -detleft - detright
    } else {
        return det;
    };
    let errbound = CCW_ERRBOUND_A * detsum;
    if det >= errbound || -det >= errbound || cfg!(quillmesh_bug = "skip_adaptive") {
        return det;
    }
    orient2d_adapt(a, b, c, detsum)
}

fn orient2d_adapt(a: Point, b: Point, c: Point, detsum: f64) -> f64 {
    let acx = a.x - c.x;
    let bcx = b.x - c.x;
    let acy = a.y - c.y;
    let bcy = b.y - c.y;
    // Stage B: exact determinant of the rounded differences.
    let (dl, dlt) = two_product(acx, bcy);
    let (dr, drt) = two_product(acy, bcx);
    let bexp = two_two_diff(dl, dlt, dr, drt);
    let mut det = estimate(&bexp);
    let errbound = CCW_ERRBOUND_B * detsum;
    if det >= errbound || -det >= errbound {
        return det;
    }
    // Stage C: first-order correction with the rounding errors of the differences.
    let acxt = two_diff_tail(a.x, c.x, acx);
    let bcxt = two_diff_tail(b.x, c.x, bcx);
    let acyt = two_diff_tail(a.y, c.y, acy);
    let bcyt = two_diff_tail(b.y, c.y, bcy);
    if acxt == 0.0 && acyt == 0.0 && bcxt == 0.0 && bcyt == 0.0 {
        return det;
    }
    let errbound = CCW_ERRBOUND_C * detsum + RESULT_ERRBOUND * det.abs();
    det += (acx * bcyt + bcy * acxt) - (acy * bcxt + bcx * acyt);
    if det >= errbound || -det >= errbound {
        return det;
    }
    // Stage D: add every remaining term exactly.
    let (mut c1, mut c2, mut d) = (Vec::new(), Vec::new(), Vec::new());
    let (s1, s0) = two_product(acxt, bcy);
    let (t1, t0) = two_product(acyt, bcx);
    fast_expansion_sum(&bexp, &two_two_diff(s1, s0, t1, t0), &mut c1);
    let (s1, s0) = two_product(acx, bcyt);
    let (t1, t0) = two_product(acy, bcxt);
    fast_expansion_sum(&c1, &two_two_diff(s1, s0, t1, t0), &mut c2);
    let (s1, s0) = two_product(acxt, bcyt);
    let (t1, t0) = two_product(acyt, bcxt);
    fast_expansion_sum(&c2, &two_two_diff(s1, s0, t1, t0), &mut d);
    *d.last().unwrap()
}

/// Positive when `d` lies strictly inside the circle through `a, b, c`, negative
/// when strictly outside, zero when cocircular, assuming `a, b, c` are
/// counterclockwise (the sign flips for a clockwise triangle). The sign is exact.
pub fn incircle(a: Point, b: Point, c: Point, d: Point) -> f64 {
    let adx = a.x - d.x;
    let bdx = b.x - d.x;
    let cdx = c.x - d.x;
    let ady = a.y - d.y;
    let bdy = b.y - d.y;
    let cdy = c.y - d.y;
    let bdxcdy = bdx * cdy;
    let cdxbdy = cdx * bdy;
    let alift = adx * adx + ady * ady;
    let cdxady = cdx * ady;
    let adxcdy = adx * cdy;
    let blift = bdx * bdx + bdy * bdy;
    let adxbdy = adx * bdy;
    let bdxady = bdx * ady;
    let clift = cdx * cdx + cdy * cdy;
    let det = alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * alift
        + (cdxady.abs() + adxcdy.abs()) * blift
        + (adxbdy.abs() + bdxady.abs()) * clift;
    let errbound = ICC_ERRBOUND_A * permanent;
    if det > errbound || -det > errbound || cfg!(quillmesh_bug = "skip_adaptive") {
        return det;
    }
    incircle_adapt(a, b, c, d, permanent)
}

fn lift_term(px: f64, py: f64, qx: f64, qy: f64, rx: f64, ry: f64) -> Vec<f64> {
    // (px^2 + py^2) * (qx*ry - rx*qy) from rounded differences, exactly.
    let (s1, s0) = two_product(qx, ry);
    let (t1, t0) = two_product(rx, qy);
    let qr = two_two_diff(s1, s0, t1, t0);
    let (mut a, mut b, mut c, mut d) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    scale_expansion(&qr, px, &mut a);
    scale_expansion(&a, px, &mut b);
    scale_expansion(&qr, py, &mut c);
    scale_expansion(&c, py, &mut a);
    fast_expansion_sum(&b, &a, &mut d);
    d
}

fn incircle_adapt(a: Point, b: Point, c: Point, d: Point, permanent: f64) -> f64 {
    let adx = a.x - d.x;
    let bdx = b.x - d.x;
    let cdx = c.x - d.x;
    let ady = a.y - d.y;
    let bdy = b.y - d.y;
    let cdy = c.y - d.y;
    // Stage B.
    let at = lift_term(adx, ady, bdx, bdy, cdx, cdy);
    let bt = lift_term(bdx, bdy, cdx, cdy, adx, ady);
    let ct = lift_term(cdx, cdy, adx, ady, bdx, bdy);
    let fin = expansion_add(&expansion_add(&at, &bt), &ct);
    let mut det = estimate(&fin);
    let errbound = ICC_ERRBOUND_B * permanent;
    if det >= errbound || -det >= errbound {
        return det;
    }
    // Stage C.
    let adxt = two_diff_tail(a.x, d.x, adx);
    let adyt = two_diff_tail(a.y, d.y, ady);
    let bdxt = two_diff_tail(b.x, d.x, bdx);
    let bdyt = two_diff_tail(b.y, d.y, bdy);
    let cdxt = two_diff_tail(c.x, d.x, cdx);
    let cdyt = two_diff_tail(c.y, d.y, cdy);
    if adxt == 0.0 && bdxt == 0.0 && cdxt == 0.0 && adyt == 0.0 && bdyt == 0.0 && cdyt == 0.0 {
        return det;
    }
    let errbound = ICC_ERRBOUND_C * permanent + RESULT_ERRBOUND * det.abs();
    det += ((adx * adx + ady * ady) * ((bdx * cdyt + cdy * bdxt) - (bdy * cdxt + cdx * bdyt))
        + 2.0 * (adx * adxt + ady * adyt) * (bdx * cdy - bdy * cdx))
        + ((bdx * bdx + bdy * bdy) * ((cdx * adyt + ady * cdxt) - (cdy * adxt + adx * cdyt))
            + 2.0 * (bdx * bdxt + bdy * bdyt) * (cdx * ady - cdy * adx))
        + ((cdx * cdx + cdy * cdy) * ((adx * bdyt + bdy * adxt) - (ady * bdxt + bdx * adyt))
            + 2.0 * (cdx * cdxt + cdy * cdyt) * (adx * bdy - ady * bdx));
    if det >= errbound || -det >= errbound {
        return det;
    }
    // Stage D: every difference is the exact two-component expansion
    // (difference, rounding tail); multiply everything out exactly.
    let ax = [adxt, adx];
    let ay = [adyt, ady];
    let bx = [bdxt, bdx];
    let by = [bdyt, bdy];
    let cx = [cdxt, cdx];
    let cy = [cdyt, cdy];
    let term = |px: &[f64], py: &[f64], qx: &[f64], qy: &[f64], rx: &[f64], ry: &[f64]| {
        let lift = expansion_add(&expansion_product(px, px), &expansion_product(py, py));
        let cross = expansion_add(&expansion_product(qx, ry), &negate(&expansion_product(rx, qy)));
        expansion_product(&lift, &cross)
    };
    let total = expansion_add(
        &expansion_add(
            &term(&ax, &ay, &bx, &by, &cx, &cy),
            &term(&bx, &by, &cx, &cy, &ax, &ay),
        ),
        &term(&cx, &cy, &ax, &ay, &bx, &by),
    );
    *total.last().unwrap()
}

/// True when `d` lies strictly inside the circle through `a, b, c`, whichever
/// way `a, b, c` turn. Collinear `a, b, c` give false.
pub fn in_circumcircle(a: Point, b: Point, c: Point, d: Point) -> bool {
    let o = orient2d(a, b, c);
    let ic = incircle(a, b, c, d);
    if o > 0.0 {
        ic > 0.0
    } else if o < 0.0 {
        if cfg!(quillmesh_bug = "incircle_cw_sign") {
            ic > 0.0
        } else {
            ic < 0.0
        }
    } else {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expansion_sum_is_exact() {
        let mut h = Vec::new();
        fast_expansion_sum(&[1e-30, 1.0], &[-1.0, 1e100], &mut h);
        assert_eq!(h, vec![1e-30, 1e100]);
        scale_expansion(&[1e-20, 3.0], 1.0 / 3.0, &mut h);
        // 3 * (1/3) is not exactly 1; the expansion keeps the error term.
        let s: f64 = h.iter().sum();
        assert!((s - 1.0).abs() < 1e-15);
        assert!(h.len() >= 2);
    }

    #[test]
    fn classic_near_collinear_case() {
        // Kettner et al.: the naive determinant gets these wrong.
        let q = Point { x: 12.0, y: 12.0 };
        let r = Point { x: 24.0, y: 24.0 };
        let p = Point { x: 0.5, y: 0.5 };
        assert_eq!(orient2d(p, q, r), 0.0);
        let p = Point {
            x: 0.5 + f64::EPSILON,
            y: 0.5,
        };
        assert!(orient2d(p, q, r) < 0.0);
    }
}
