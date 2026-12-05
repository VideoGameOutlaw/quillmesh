//! Exact reference arithmetic: a small signed big integer and exact versions of
//! the predicates. Every finite `f64` is an integer times a power of two, so a
//! set of points scaled to their smallest common exponent becomes a set of
//! integer points, and determinants over them are exact integers. This is slow
//! and exists to check the fast adaptive predicates and the meshes.

use crate::Point;
use std::cmp::Ordering;

/// Signed arbitrary-precision integer (sign and little-endian base-2^32 magnitude).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    mag: Vec<u32>,
}

fn trim(v: &mut Vec<u32>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    Ordering::Equal
}

fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::with_capacity(a.len().max(b.len()) + 1);
    let mut carry = 0u64;
    for i in 0..a.len().max(b.len()) {
        let s = *a.get(i).unwrap_or(&0) as u64 + *b.get(i).unwrap_or(&0) as u64 + carry;
        out.push(s as u32);
        carry = s >> 32;
    }
    if carry != 0 {
        out.push(carry as u32);
    }
    out
}

/// `a - b` for `|a| >= |b|`.
fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::with_capacity(a.len());
    let mut borrow = 0i64;
    for (i, &ai) in a.iter().enumerate() {
        let mut d = ai as i64 - *b.get(i).unwrap_or(&0) as i64 - borrow;
        borrow = 0;
        if d < 0 {
            d += 1 << 32;
            borrow = 1;
        }
        out.push(d as u32);
    }
    trim(&mut out);
    out
}

impl BigInt {
    pub fn zero() -> BigInt {
        BigInt {
            neg: false,
            mag: Vec::new(),
        }
    }

    pub fn from_i64(v: i64) -> BigInt {
        let m = v.unsigned_abs();
        let mut mag = vec![m as u32, (m >> 32) as u32];
        trim(&mut mag);
        BigInt { neg: v < 0, mag }
    }

    /// -1, 0 or 1.
    pub fn signum(&self) -> i32 {
        if self.mag.is_empty() {
            0
        } else if self.neg {
            -1
        } else {
            1
        }
    }

    pub fn shl(&self, bits: u32) -> BigInt {
        if self.mag.is_empty() {
            return self.clone();
        }
        let (words, rem) = ((bits / 32) as usize, bits % 32);
        let mut mag = vec![0u32; words];
        let mut carry = 0u32;
        for &w in &self.mag {
            if rem == 0 {
                mag.push(w);
            } else {
                mag.push((w << rem) | carry);
                carry = w >> (32 - rem);
            }
        }
        if carry != 0 {
            mag.push(carry);
        }
        BigInt { neg: self.neg, mag }
    }

    pub fn add(&self, o: &BigInt) -> BigInt {
        if self.neg == o.neg {
            return BigInt {
                neg: self.neg,
                mag: add_mag(&self.mag, &o.mag),
            };
        }
        match cmp_mag(&self.mag, &o.mag) {
            Ordering::Equal => BigInt::zero(),
            Ordering::Greater => BigInt {
                neg: self.neg,
                mag: sub_mag(&self.mag, &o.mag),
            },
            Ordering::Less => BigInt {
                neg: o.neg,
                mag: sub_mag(&o.mag, &self.mag),
            },
        }
    }

    pub fn neg(&self) -> BigInt {
        BigInt {
            neg: !self.neg && !self.mag.is_empty(),
            mag: self.mag.clone(),
        }
    }

    pub fn sub(&self, o: &BigInt) -> BigInt {
        self.add(&o.neg())
    }

    pub fn mul(&self, o: &BigInt) -> BigInt {
        if self.mag.is_empty() || o.mag.is_empty() {
            return BigInt::zero();
        }
        let mut out = vec![0u32; self.mag.len() + o.mag.len()];
        for (i, &a) in self.mag.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &b) in o.mag.iter().enumerate() {
                let t = out[i + j] as u64 + a as u64 * b as u64 + carry;
                out[i + j] = t as u32;
                carry = t >> 32;
            }
            out[i + o.mag.len()] = carry as u32;
        }
        trim(&mut out);
        BigInt {
            neg: self.neg != o.neg,
            mag: out,
        }
    }
}

/// Splits a finite double into `(mantissa, exponent)` with `x = mantissa * 2^exponent`.
pub fn decompose(x: f64) -> (i64, i32) {
    assert!(x.is_finite(), "exact arithmetic needs finite input");
    let bits = x.to_bits();
    let sign = if bits >> 63 == 1 { -1 } else { 1 };
    let e = ((bits >> 52) & 0x7ff) as i32;
    let frac = (bits & ((1u64 << 52) - 1)) as i64;
    if e == 0 {
        (sign * frac, -1074)
    } else {
        (sign * (frac | (1 << 52)), e - 1075)
    }
}

/// Points scaled exactly to integers sharing one power-of-two exponent.
pub struct ExactPoints {
    pub xy: Vec<(BigInt, BigInt)>,
}

impl ExactPoints {
    pub fn new(pts: &[Point]) -> ExactPoints {
        let parts: Vec<_> = pts.iter().map(|p| (decompose(p.x), decompose(p.y))).collect();
        let emin = parts.iter().flat_map(|(a, b)| [a.1, b.1]).min().unwrap_or(0);
        let scale = |(m, e): (i64, i32)| BigInt::from_i64(m).shl((e - emin) as u32);
        ExactPoints {
            xy: parts.into_iter().map(|(a, b)| (scale(a), scale(b))).collect(),
        }
    }

    /// Sign of the exact orientation determinant of points `a, b, c`.
    pub fn orient(&self, a: usize, b: usize, c: usize) -> i32 {
        self.cross(a, b, c).signum()
    }

    /// Exact `(a - c) x (b - c)`, in units of the common exponent squared.
    pub fn cross(&self, a: usize, b: usize, c: usize) -> BigInt {
        let (ax, ay) = &self.xy[a];
        let (bx, by) = &self.xy[b];
        let (cx, cy) = &self.xy[c];
        ax.sub(cx).mul(&by.sub(cy)).sub(&ay.sub(cy).mul(&bx.sub(cx)))
    }

    /// Sign of the exact incircle determinant (positive: `d` inside the circle of
    /// counterclockwise `a, b, c`).
    pub fn incircle(&self, a: usize, b: usize, c: usize, d: usize) -> i32 {
        let (dx, dy) = &self.xy[d];
        let rel = |i: usize| {
            let (x, y) = &self.xy[i];
            let (x, y) = (x.sub(dx), y.sub(dy));
            let lift = x.mul(&x).add(&y.mul(&y));
            (x, y, lift)
        };
        let (ax, ay, al) = rel(a);
        let (bx, by, bl) = rel(b);
        let (cx, cy, cl) = rel(c);
        let t1 = al.mul(&bx.mul(&cy).sub(&cx.mul(&by)));
        let t2 = bl.mul(&cx.mul(&ay).sub(&ax.mul(&cy)));
        let t3 = cl.mul(&ax.mul(&by).sub(&bx.mul(&ay)));
        t1.add(&t2).add(&t3).signum()
    }

    /// Exact twice-area of a polygon given by vertex indices (shoelace formula).
    pub fn twice_area(&self, poly: &[usize]) -> BigInt {
        let mut s = BigInt::zero();
        for i in 0..poly.len() {
            let (x0, y0) = &self.xy[poly[i]];
            let (x1, y1) = &self.xy[poly[(i + 1) % poly.len()]];
            s = s.add(&x0.mul(y1).sub(&x1.mul(y0)));
        }
        s
    }

    /// Convex hull (counterclockwise, no collinear points) by Andrew's monotone
    /// chain with exact orientation.
    pub fn hull(&self, pts: &[Point]) -> Vec<usize> {
        let mut idx: Vec<usize> = (0..pts.len()).collect();
        idx.sort_by(|&a, &b| pts[a].x.total_cmp(&pts[b].x).then(pts[a].y.total_cmp(&pts[b].y)));
        idx.dedup_by(|a, b| pts[*a] == pts[*b]);
        if idx.len() < 3 {
            return idx;
        }
        let mut h: Vec<usize> = Vec::new();
        for pass in 0..2 {
            let start = h.len();
            let it: Box<dyn Iterator<Item = &usize>> = if pass == 0 {
                Box::new(idx.iter())
            } else {
                Box::new(idx.iter().rev())
            };
            for &p in it {
                while h.len() >= start + 2 && self.orient(h[h.len() - 2], h[h.len() - 1], p) <= 0 {
                    h.pop();
                }
                h.push(p);
            }
            h.pop();
        }
        h
    }
}

/// Exact sign of `orient2d`.
pub fn orient_sign(a: Point, b: Point, c: Point) -> i32 {
    ExactPoints::new(&[a, b, c]).orient(0, 1, 2)
}

/// Exact sign of `incircle`.
pub fn incircle_sign(a: Point, b: Point, c: Point, d: Point) -> i32 {
    ExactPoints::new(&[a, b, c, d]).incircle(0, 1, 2, 3)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bigint_arithmetic() {
        let a = BigInt::from_i64(i64::MAX);
        let sq = a.mul(&a);
        let back = sq.sub(&a.mul(&BigInt::from_i64(i64::MAX - 1)));
        assert_eq!(back, a);
        assert_eq!(BigInt::from_i64(-5).add(&BigInt::from_i64(5)).signum(), 0);
        assert_eq!(
            BigInt::from_i64(3)
                .shl(70)
                .sub(&BigInt::from_i64(1).shl(71))
                .mul(&BigInt::from_i64(-1))
                .signum(),
            -1
        );
    }

    #[test]
    fn decompose_round_trips() {
        for x in [1.0, -0.1, 5e-324, 1e300, 0.0, 3.5] {
            let (m, e) = decompose(x);
            let mut v = m as f64;
            let mut k = e;
            while k > 0 {
                v *= 2.0;
                k -= 1;
            }
            while k < 0 {
                v /= 2.0;
                k += 1;
            }
            assert_eq!(v, x);
        }
    }
}
