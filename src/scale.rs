//! Keeps coordinates inside the range where the adaptive predicates are exact.
//!
//! Shewchuk's predicates are exact only while no intermediate value overflows
//! or loses bits to underflow. `incircle` is a degree-4 polynomial in the
//! coordinate differences, so (with the largest coordinate `M`) its largest
//! term is about `200 M^4`, and every term of its exact expansion is a multiple
//! of `2^(4L)` where `2^L` is the lowest set bit among all coordinates. Both
//! stay representable when `M < 2^241` and `L >= -268` (`4 * -268 >= -1074`,
//! the smallest subnormal exponent).
//!
//! Multiplying every coordinate by a power of two is exact and does not change
//! any predicate sign, so input that is merely tiny (1e-300) or huge (1e300) is
//! scaled into range, meshed, and scaled back bit for bit. Input whose own
//! dynamic range is too wide (more than 508 binary places between the highest
//! and the lowest set bit, e.g. 1 next to 1e-200) cannot be fixed by scaling
//! and is rejected.

use crate::{Error, Point};

/// Lowest allowed exponent of a coordinate's lowest set bit.
const LOW: i32 = -268;
/// Highest allowed exponent of a coordinate's highest set bit.
const HIGH: i32 = 240;
/// Scaling only happens when the largest coordinate is outside 2^±BAND, so
/// ordinary input is used exactly as given.
const BAND: i32 = 100;

/// `(lowest set bit, highest set bit)` exponents of a nonzero finite double.
fn bit_range(x: f64) -> (i32, i32) {
    let bits = x.to_bits();
    let e = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (m, e) = if e == 0 {
        (frac, -1074)
    } else {
        (frac | (1 << 52), e - 1075)
    };
    (e + m.trailing_zeros() as i32, e + 63 - m.leading_zeros() as i32)
}

/// Is this (scaled) coordinate safe for the predicates?
pub(crate) fn safe(x: f64) -> bool {
    if x == 0.0 {
        return true;
    }
    if !x.is_finite() {
        return false;
    }
    let (lo, hi) = bit_range(x);
    lo >= LOW && hi <= HIGH
}

pub(crate) fn safe_point(p: Point) -> bool {
    safe(p.x) && safe(p.y)
}

/// `x * 2^k`, exact when the result is a normal double (or zero).
pub(crate) fn ldexp(mut x: f64, mut k: i32) -> f64 {
    let step = |k: i32| f64::from_bits(((k + 1023) as u64) << 52);
    while k > 1000 {
        x *= step(1000);
        k -= 1000;
    }
    while k < -1000 {
        x *= step(-1000);
        k += 1000;
    }
    x * step(k)
}

/// The power of two to multiply finite, distinct points by, or an error when no
/// power of two brings every coordinate into the safe range.
pub(crate) fn exponent_for(points: &[Point]) -> Result<i32, Error> {
    let (mut lo, mut hi) = (i32::MAX, i32::MIN);
    for p in points {
        for c in [p.x, p.y] {
            if c != 0.0 {
                let (l, h) = bit_range(c);
                lo = lo.min(l);
                hi = hi.max(h);
            }
        }
    }
    if hi == i32::MIN {
        return Ok(0);
    }
    if lo >= LOW && (-BAND..=BAND).contains(&hi) {
        return Ok(0);
    }
    // Any s with lo + s >= LOW and hi + s <= HIGH works; prefer the one that
    // puts the largest coordinate nearest 1.
    let (smin, smax) = (LOW - lo, HIGH - hi);
    if smin > smax {
        return Err(Error::CoordinateRange);
    }
    Ok((-hi).clamp(smin, smax))
}

pub(crate) fn scale_point(p: Point, k: i32) -> Point {
    if k == 0 {
        p
    } else {
        Point::new(ldexp(p.x, k), ldexp(p.y, k))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bit_ranges() {
        assert_eq!(bit_range(1.0), (0, 0));
        assert_eq!(bit_range(3.0), (0, 1));
        assert_eq!(bit_range(-0.375), (-3, -2));
        assert_eq!(bit_range(f64::from_bits(1)), (-1074, -1074));
        assert_eq!(ldexp(1.5, -1070), 1.5 * 2f64.powi(-1000) * 2f64.powi(-70));
        assert_eq!(ldexp(ldexp(0.1, -1000), 1000), 0.1);
        assert_eq!(ldexp(ldexp(1e-300, 1100), -1100), 1e-300);
    }

    #[test]
    fn exponents() {
        let p = |x, y| Point::new(x, y);
        assert_eq!(exponent_for(&[p(0.0, 0.0), p(1.0, 3.0)]), Ok(0));
        assert_eq!(exponent_for(&[p(1e-300, 0.0), p(0.0, 2e-300)]).unwrap(), 996);
        assert!(exponent_for(&[p(1e300, 0.0)]).unwrap() < 0);
        // 1e-90 next to 1 fits once scaled up; 1e-200 next to 1 cannot.
        let s = exponent_for(&[p(1.0, 1e-90)]).unwrap();
        assert!(s > 0 && s <= HIGH);
        assert_eq!(exponent_for(&[p(1.0, 1e-200)]), Err(Error::CoordinateRange));
    }
}
