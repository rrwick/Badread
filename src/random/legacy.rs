// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

//! Sampling rules of NumPy 2.2.2 RandomState, including its draw order.
//! Explicit mul_add calls match the fused operations in the pinned macOS
//! arm64 build. Separate multiplication and addition change the last bit.
//! See the notices alongside this file.

use super::mt::Mt19937;


pub(super) struct Distributions {
    rng: Mt19937,
    spare: Option<f64>,
}

impl Distributions {
    pub(super) fn new(seed: u32) -> Self {
        Self { rng: Mt19937::numpy(seed), spare: None }
    }

    pub(super) fn normal(&mut self) -> f64 {
        if let Some(value) = self.spare.take() {
            return value;
        }
        loop {
            let x = 2.0 * self.rng.uniform() - 1.0;
            let y = 2.0 * self.rng.uniform() - 1.0;
            let r = x.mul_add(x, y * y);
            if r > 0.0 && r < 1.0 {
                let factor = (-2.0 * r.ln() / r).sqrt();
                self.spare = Some(factor * x);
                return factor * y;
            }
        }
    }

    fn exponential(&mut self) -> f64 {
        -(1.0 - self.rng.uniform()).ln()
    }

    pub(super) fn gamma(&mut self, shape: f64) -> f64 {
        if shape == 0.0 {
            return 0.0;
        }
        if shape == 1.0 {
            return self.exponential();
        }
        if shape < 1.0 {
            loop {
                let u = self.rng.uniform();
                let v = self.exponential();
                let (base, limit) = if u <= 1.0 - shape {
                    (u, v)
                } else {
                    let y = -((1.0 - u) / shape).ln();
                    (shape.mul_add(y, 1.0 - shape), v + y)
                };
                let draw = base.powf(1.0 / shape);
                if draw <= limit {
                    return draw;
                }
            }
        }

        // Marsaglia and Tsang. Use the same spare normal as normal().
        let d = shape - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.normal();
            let root = c.mul_add(x, 1.0);
            if root <= 0.0 {
                continue;
            }
            let v = root * root * root;
            let u = self.rng.uniform();
            let square = x * x;
            if u < (-0.0331 * square).mul_add(square, 1.0) ||
                    u.ln() < (0.5 * x).mul_add(x, d * (1.0 - v + v.ln())) {
                return d * v;
            }
        }
    }

    pub(super) fn beta(&mut self, a: f64, b: f64) -> f64 {
        if a > 1.0 || b > 1.0 {
            let x = self.gamma(a);
            let y = self.gamma(b);
            return x / (x + y);
        }

        // Jöhnk's method, with a log-space fallback for underflow.
        loop {
            let u = self.rng.uniform();
            let v = self.rng.uniform();
            let x = u.powf(1.0 / a);
            let y = v.powf(1.0 / b);
            if x + y > 1.0 {
                continue;
            }
            if x + y > 0.0 {
                return x / (x + y);
            }
            let lx = u.ln() / a;
            let ly = v.ln() / b;
            let offset = lx.max(ly);
            let x = lx - offset;
            let y = ly - offset;
            return (x - (x.exp() + y.exp()).ln()).exp();
        }
    }

    pub(super) fn geometric(&mut self, p: f64) -> usize {
        let u = self.rng.uniform();
        if p < 1.0 / 3.0 {
            return ((-u).ln_1p() / (1.0 - p).ln()).ceil() as usize;
        }
        let mut mass = p;
        let mut sum = mass;
        let mut k = 1;
        while u > sum {
            mass *= 1.0 - p;
            sum += mass;
            k += 1;
        }
        k
    }
}
