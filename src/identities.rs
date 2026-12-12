// Two values select a normal qscore distribution. Three select beta identities.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use crate::misc::{float_to_str, parameters, print_in_two_columns, quit_with_error, scientific};
use crate::quickhist::quickhist_beta;
use crate::random::Random;
use crate::settings::{MIN_MEAN_READ_IDENTITY, MIN_MEAN_READ_QSCORE};


/// With two --identity values we draw a qscore from a normal distribution. With three we
/// draw an identity from a scaled beta distribution, unless all reads have the same identity.
pub enum Identities {
    Constant(f64),
    Normal { mean: f64, stdev: f64 },
    Beta { mean: f64, max: f64, stdev: f64, a: f64, b: f64 },
}

impl Identities {
    pub fn new(text: &str) -> Self {
        let values = parameters(text, "identity", 2);
        match *values.as_slice() {
            [mean, stdev] => {
                if mean <= MIN_MEAN_READ_QSCORE {
                    quit_with_error(&format!("mean read identity must be at least {MIN_MEAN_READ_QSCORE}"));
                }
                if stdev < 0.0 {
                    quit_with_error("read qscore stdev cannot be negative");
                }
                Self::Normal { mean, stdev }
            }
            [mean, max, stdev] => {
                for (label, value) in [("mean", mean), ("max", max)] {
                    if value > 100.0 {
                        quit_with_error(&format!("{label} read identity cannot be more than 100"));
                    }
                    if value <= MIN_MEAN_READ_IDENTITY {
                        quit_with_error(&format!("{label} read identity must be at \
                                                  least {MIN_MEAN_READ_IDENTITY}"));
                    }
                }
                if mean > max {
                    quit_with_error(&format!("mean identity ({mean:?}) cannot be larger than \
                                              max identity ({max:?})"));
                }
                if stdev < 0.0 {
                    quit_with_error("read identity stdev cannot be negative");
                }
                if mean == max || stdev == 0.0 {
                    return Self::Constant(mean / 100.0);
                }
                let (a, b) = beta_parameters(mean, stdev, max);
                Self::Beta { mean: mean / 100.0, max: max / 100.0, stdev: stdev / 100.0, a, b }
            }
            _ => quit_with_error("could not parse --identity values"),
        }
    }

    pub fn print_summary(&self) {
        match *self {
            Self::Constant(value) => {
                eprintln!("\nUsing a constant read identity of {:?}%", value * 100.0)
            }
            Self::Normal { mean, stdev: 0.0 } => {
                eprintln!("\nUsing a constant read qscore of {mean:?}")
            }
            Self::Normal { mean, stdev } => {
                eprintln!("\nGenerating read qscores from a normal distribution:");
                eprintln!("  mean  = {:>3}", float_to_str(mean));
                eprintln!("  stdev = {:>3}", float_to_str(stdev));
            }
            Self::Beta { mean, max, stdev, a, b } => {
                eprintln!("\nGenerating read identities from a beta distribution:");
                let left = [format!("  mean  = {:>3}%", float_to_str(mean * 100.0)),
                            format!("  max   = {:>3}%", float_to_str(max * 100.0)),
                            format!("  stdev = {:>3}%", float_to_str(stdev * 100.0))];
                let right = ["shape parameters:".to_owned(),
                             format!("  alpha = {}", scientific(a)),
                             format!("  beta  = {}", scientific(b))];
                print_in_two_columns(left, right);
                quickhist_beta(a, b, max);
            }
        }
    }

    pub fn get_identity(&self, rng: &mut Random) -> f64 {
        loop {
            let identity = match *self {
                Self::Constant(value) => value,
                Self::Beta { max, a, b, .. } => max * rng.beta(a, b),
                // Even a zero standard deviation consumes a normal draw in Python.
                Self::Normal { mean, stdev } => {
                    1.0 - 10.0_f64.powf(-rng.normal(mean, stdev) / 10.0)
                }
            };
            if (0.0..=1.0).contains(&identity) {
                return identity;
            }
        }
    }
}


fn beta_parameters(mean: f64, stdev: f64, max: f64) -> (f64, f64) {
    let a = ((1.0 - mean / max) / (stdev / max).powi(2) - max / mean) * (mean / max).powi(2);
    let b = a * (max / mean - 1.0);
    if !a.is_finite() || !b.is_finite() || a <= 0.0 || b <= 0.0 {
        quit_with_error("invalid beta parameters for identity distribution - \
                         trying increasing the maximum identity or reducing the standard deviation");
    }
    (a, b)
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_constant_modes_and_rng_state() {
        let mut rng = Random::new(1);
        let mut expected = Random::new(1);
        assert_eq!(Identities::new("91,91,3").get_identity(&mut rng), 0.91);
        assert_eq!(Identities::new("92,95,0").get_identity(&mut rng), 0.92);
        assert_eq!(Identities::new("20,0").get_identity(&mut rng), 0.99);
        expected.normal(20.0, 0.0);
        assert_eq!(rng.normal(0.0, 1.0), expected.normal(0.0, 1.0));
    }

    #[test]
    fn test_beta_distribution() {
        let identities = Identities::new("95,99,2.5");
        let mut rng = Random::new(42);
        let samples: Vec<_> = (0..10_000).map(|_| identities.get_identity(&mut rng)).collect();
        assert!(samples.iter().all(|&x| (0.0..=0.99).contains(&x)));
        let mean = samples.iter().sum::<f64>() / samples.len() as f64;
        let variance = samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / samples.len() as f64;
        assert!((mean - 0.95).abs() < 0.002);
        assert!((variance.sqrt() - 0.025).abs() < 0.002);
    }

    #[test]
    #[should_panic(expected = "cannot be larger than max identity")]
    fn test_mean_above_max() {
        Identities::new("95,90,2");
    }

    #[test]
    #[should_panic(expected = "invalid beta parameters")]
    fn test_invalid_beta() {
        Identities::new("95,99,50");
    }
}
