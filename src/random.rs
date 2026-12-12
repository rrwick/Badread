// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

//! The simulation owns one random source. All compatibility state is private
//! to this module. The caller controls draw order, including rejected reads.

mod legacy;
mod mt;

use legacy::Distributions;
use mt::Mt19937;


pub struct Random {
    choices: Mt19937,
    distributions: Distributions,
}

impl Random {
    /// NumPy limits Badread's integer seeds to the unsigned 32-bit range.
    pub fn new(seed: u32) -> Self {
        Self { choices: Mt19937::python(seed), distributions: Distributions::new(seed) }
    }

    /// A uniform draw from [0, 1).
    pub fn uniform(&mut self) -> f64 {
        self.choices.uniform()
    }

    /// An index in 0..len, as used by choice() and inclusive randint(0, len-1).
    pub fn index(&mut self, len: usize) -> usize {
        assert!(len > 0);
        // CPython uses len.bit_length(), even for powers of two and len == 1.
        let bits = usize::BITS - len.leading_zeros();
        loop {
            let value = self.choices.bits(bits) as usize;
            if value < len {
                return value;
            }
        }
    }

    /// Select an index, preserving the original order and probability boundaries.
    pub fn weighted_index(&mut self, weights: &Weights) -> usize {
        let (total, cutoffs) = weights.0.split_last().unwrap();
        let sample = self.uniform() * total;
        cutoffs.partition_point(|&end| end <= sample)
    }

    /// The full 128-bit integer for the read name, without UUID version bits.
    pub fn read_id(&mut self) -> u128 {
        self.choices.bits(128)
    }

    pub fn normal(&mut self, mean: f64, stdev: f64) -> f64 {
        assert!(stdev >= 0.0);
        stdev.mul_add(self.distributions.normal(), mean)
    }

    pub fn gamma(&mut self, shape: f64, scale: f64) -> f64 {
        assert!(shape >= 0.0 && scale >= 0.0);
        scale * self.distributions.gamma(shape)
    }

    pub fn beta(&mut self, a: f64, b: f64) -> f64 {
        assert!(a > 0.0 && b > 0.0);
        self.distributions.beta(a, b)
    }

    pub fn geometric(&mut self, p: f64) -> usize {
        assert!(p > 0.0 && p <= 1.0);
        self.distributions.geometric(p)
    }
}


/// A reusable table for repeated choices with the same relative weights.
pub struct Weights(Vec<f64>);

impl Weights {
    pub fn new(weights: &[f64]) -> Self {
        let mut total = 0.0;
        let mut cumulative = Vec::with_capacity(weights.len());
        for &weight in weights {
            assert!(weight >= 0.0);
            total += weight;
            cumulative.push(total);
        }
        assert!(total.is_finite() && total > 0.0);
        Self(cumulative)
    }
}


#[cfg(test)]
mod tests;
