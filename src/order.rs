//! Insertion order for incremental construction: a biased randomized insertion
//! order (BRIO, Amenta, Choi and Rote) whose rounds are each sorted along a
//! Hilbert curve, so that consecutive points are close and walks are short.

use crate::Point;

/// SplitMix64: small, fast, and identical on every platform.
#[derive(Clone)]
pub struct Rng(pub u64);

impl Rng {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform in `[0, n)`.
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }

    /// Uniform in `[0, 1)`.
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Index of grid cell `(x, y)` along a Hilbert curve of side `2^order`.
pub fn hilbert_index(order: u32, mut x: u32, mut y: u32) -> u64 {
    let n = 1u32 << order;
    let mut d = 0u64;
    let mut s = n / 2;
    while s > 0 {
        let rx = u32::from(x & s > 0);
        let ry = u32::from(y & s > 0);
        d += s as u64 * s as u64 * ((3 * rx) ^ ry) as u64;
        if ry == 0 {
            if rx == 1 {
                x = n - 1 - x;
                y = n - 1 - y;
            }
            std::mem::swap(&mut x, &mut y);
        }
        s /= 2;
    }
    d
}

/// BRIO order of `idx` (indices into `pts`): shuffle, cut into rounds of
/// doubling size, sort each round by Hilbert index.
pub fn brio(pts: &[Point], idx: &mut [usize], seed: u64) {
    let n = idx.len();
    if n < 3 {
        return;
    }
    let mut rng = Rng(seed);
    for i in (1..n).rev() {
        idx.swap(i, rng.below(i + 1));
    }
    let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    for &i in idx.iter() {
        x0 = x0.min(pts[i].x);
        y0 = y0.min(pts[i].y);
        x1 = x1.max(pts[i].x);
        y1 = y1.max(pts[i].y);
    }
    let span = (x1 - x0).max(y1 - y0).max(f64::MIN_POSITIVE);
    let order = 16;
    let cells = ((1u32 << order) - 1) as f64;
    let key = |p: Point| {
        let gx = ((p.x - x0) / span * cells) as u32;
        let gy = ((p.y - y0) / span * cells) as u32;
        hilbert_index(order, gx, gy)
    };
    // Keys are computed once per point (sorting by a computed key would
    // evaluate it at every comparison); the position breaks ties, so the
    // unstable sort gives the same order as a stable one.
    let mut keyed: Vec<(u64, usize, usize)> = Vec::with_capacity(n);
    let mut start = 0;
    let mut end = n.min(64);
    loop {
        keyed.clear();
        keyed.extend(
            idx[start..end]
                .iter()
                .enumerate()
                .map(|(pos, &i)| (key(pts[i]), pos, i)),
        );
        keyed.sort_unstable_by_key(|&(k, pos, _)| (k, pos));
        for (slot, &(_, _, i)) in idx[start..end].iter_mut().zip(&keyed) {
            *slot = i;
        }
        if end == n {
            break;
        }
        start = end;
        end = if n - end < 2 * end { n } else { 2 * end };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hilbert_visits_neighbours() {
        // Consecutive Hilbert indices are adjacent grid cells.
        let mut cells = vec![(0u32, 0u32); 256];
        for x in 0..16 {
            for y in 0..16 {
                cells[hilbert_index(4, x, y) as usize] = (x, y);
            }
        }
        for w in cells.windows(2) {
            let d = w[0].0.abs_diff(w[1].0) + w[0].1.abs_diff(w[1].1);
            assert_eq!(d, 1);
        }
    }
}
