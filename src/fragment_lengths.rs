// Fragment lengths are either constant or gamma distributed.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use rand::{Rng, RngExt};
use rand_distr::Gamma;
use statrs::function::gamma::gamma_lr;

use crate::misc::{float_to_str, parameters, print_in_two_columns, quit_with_error, scientific};
use crate::quickhist::quickhist_gamma;
use crate::settings::MIN_MEAN_READ_LENGTH;


pub struct FragmentLengths {
    mean: f64,
    stdev: f64,
    shape: f64,
    scale: f64,
    gamma: Option<Gamma<f64>>,
}

impl FragmentLengths {
    pub fn new(text: &str) -> Self {
        let [mean, stdev] = parameters(text, "length");
        if mean <= MIN_MEAN_READ_LENGTH {
            quit_with_error(&format!("mean read length must be greater than {}",
                                     MIN_MEAN_READ_LENGTH));
        }
        if stdev < 0.0 {
            quit_with_error("read length stdev cannot be negative");
        }

        let variance = stdev.powi(2);
        let shape = if stdev == 0.0 { 0.0 } else { mean.powi(2) / variance };
        let scale = variance / mean;
        if stdev > 0.0 && (!shape.is_finite() || shape <= 0.0 ||
                           scale <= 0.0 || !scale.is_finite()) {
            quit_with_error("invalid gamma parameters for fragment length distribution");
        }
        let gamma = (stdev > 0.0).then(|| Gamma::new(shape, scale).unwrap());
        Self { mean, stdev, shape, scale, gamma }
    }

    pub fn print_summary(&self) {
        if self.stdev == 0.0 {
            eprintln!("\nUsing a constant fragment length of {:?} bp", self.mean);
            return;
        }
        let rate = self.mean / self.stdev.powi(2);
        let n50 = find_n50(self.shape, rate);
        eprintln!("\nGenerating fragment lengths from a gamma distribution:");
        let left = [format!("  mean  = {:>6} bp", float_to_str(self.mean)),
                    format!("  stdev = {:>6} bp", float_to_str(self.stdev)),
                    format!("  N50   = {n50:>6} bp")];
        let right = ["parameters:".to_owned(),
                     format!("  k (shape)     = {}", scientific(self.shape)),
                     format!("  theta (scale) = {}", scientific(self.scale))];
        print_in_two_columns(left, right);
        quickhist_gamma(self.shape, rate, n50);
    }

    pub fn get_fragment_length(&self, rng: &mut impl Rng) -> usize {
        let length = self.gamma.map_or(self.mean, |gamma| rng.sample(gamma));
        (length.round_ties_even() as usize).max(1)
    }
}


/// The length-weighted distribution is gamma with shape increased by one.
/// Use the same binary search and stopping tolerance as fragment_lengths.py.
fn find_n50(shape: f64, rate: f64) -> usize {
    let below = |x: f64| gamma_lr(shape + 1.0, x * rate) < 0.5;
    let (mut low, mut high) = (0.0, 1.0);
    while below(high) {
        low = high;
        high *= 2.0;
    }
    loop {
        let mid = (low + high) / 2.0;
        if high - low < 0.01 || mid == low || mid == high {
            return mid.round_ties_even() as usize;
        }
        if below(mid) {
            low = mid;
        } else {
            high = mid;
        }
    }
}


#[cfg(test)]
mod tests {
    use super::*;
    use crate::random::rng_for_stream;

    #[test]
    fn test_constant_does_not_consume_draws() {
        let mut rng = rng_for_stream(7, 0);
        assert_eq!(FragmentLengths::new("1000.5,0").get_fragment_length(&mut rng), 1000);
        assert_eq!(rng.get_word_pos(), 0);
    }

    #[test]
    fn test_gamma_parameters() {
        let lengths = FragmentLengths::new("3000,2000");
        assert_eq!(lengths.shape, 2.25);
        assert_eq!(lengths.scale, 4000.0 / 3.0);
        let mut rng = rng_for_stream(7, 0);
        let short = FragmentLengths::new("101,1000");
        for _ in 0..100 {
            assert!(short.get_fragment_length(&mut rng) >= 1);
        }
    }

    #[test]
    fn test_gamma_distribution() {
        let lengths = FragmentLengths::new("3000,2000");
        let mut rng = rng_for_stream(7, 0);
        let samples: Vec<_> = (0..10_000).map(|_| lengths.get_fragment_length(&mut rng) as f64)
                                         .collect();
        let mean = samples.iter().sum::<f64>() / samples.len() as f64;
        let variance = samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>()
                       / samples.len() as f64;
        assert!((mean - 3000.0).abs() < 120.0);
        assert!((variance.sqrt() - 2000.0).abs() < 120.0);
    }

    #[test]
    #[should_panic(expected = "--length requires 2 comma-separated values")]
    fn test_extra_length_parameter() {
        FragmentLengths::new("500,100,20");
    }

    #[test]
    #[should_panic(expected = "mean read length must be greater than 100")]
    fn test_minimum_mean_length() {
        // v0.4.2 rejects the boundary value too.
        FragmentLengths::new("100,0");
    }

    #[test]
    fn test_n50() {
        assert_eq!(find_n50(2.25, 3000.0 / 4000000.0), 3898);
        assert_eq!(find_n50(300.0_f64.powi(2) / 180.0_f64.powi(2), 300.0 / 32400.0), 373);
    }
}
