//! Deterministic elementary functions built only from `+ - * / sqrt` (all
//! correctly rounded in IEEE-754), so angle bounds and reported angles do not
//! depend on the platform's libm.

pub const PI: f64 = std::f64::consts::PI;

/// Arctangent for any finite `x`.
pub fn atan(x: f64) -> f64 {
    if x < 0.0 {
        return -atan(-x);
    }
    if x > 1.0 {
        return PI / 2.0 - atan(1.0 / x);
    }
    // Two half-angle reductions: atan(x) = 2 atan(x / (1 + sqrt(1 + x^2))).
    let r1 = x / (1.0 + (1.0 + x * x).sqrt());
    let r = r1 / (1.0 + (1.0 + r1 * r1).sqrt());
    // |r| <= tan(pi/16) < 0.2: the Taylor series converges fast.
    let r2 = r * r;
    let mut term = r;
    let mut sum = 0.0;
    for k in 0..24 {
        sum += term / (2 * k + 1) as f64;
        term *= -r2;
    }
    4.0 * sum
}

/// Two-argument arctangent in `(-pi, pi]`.
pub fn atan2(y: f64, x: f64) -> f64 {
    if x > 0.0 {
        atan(y / x)
    } else if x < 0.0 {
        if y >= 0.0 {
            atan(y / x) + PI
        } else {
            atan(y / x) - PI
        }
    } else if y > 0.0 {
        PI / 2.0
    } else if y < 0.0 {
        -PI / 2.0
    } else {
        0.0
    }
}

/// Cosine of an angle in degrees, for angles in `[0, 180]`.
pub fn cos_deg(deg: f64) -> f64 {
    if deg > 90.0 {
        return -cos_deg(180.0 - deg);
    }
    let x = deg * PI / 180.0;
    let x2 = x * x;
    let mut term = 1.0;
    let mut sum = 0.0;
    for k in 0..20 {
        sum += term;
        term *= -x2 / (((2 * k + 1) * (2 * k + 2)) as f64);
    }
    sum
}

/// Angle at `o` between rays `o->a` and `o->b`, in degrees.
pub fn angle_deg(o: crate::Point, a: crate::Point, b: crate::Point) -> f64 {
    let (ux, uy, vx, vy) = (a.x - o.x, a.y - o.y, b.x - o.x, b.y - o.y);
    let cross = ux * vy - uy * vx;
    let dot = ux * vx + uy * vy;
    atan2(cross.abs(), dot) * 180.0 / PI
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_values() {
        assert!((atan(1.0) - PI / 4.0).abs() < 1e-15);
        assert!((atan2(1.0, -1.0) - 3.0 * PI / 4.0).abs() < 1e-15);
        assert!((cos_deg(60.0) - 0.5).abs() < 1e-15);
        assert!((cos_deg(120.0) + 0.5).abs() < 1e-15);
        let p = |x, y| crate::Point { x, y };
        assert!((angle_deg(p(0.0, 0.0), p(1.0, 0.0), p(1.0, 3f64.sqrt())) - 60.0).abs() < 1e-12);
    }
}
