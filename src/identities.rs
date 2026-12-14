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

use rand::{Rng, RngExt};
use rand_distr::{Beta, Normal};

use crate::misc::{float_to_str, parse_values, print_in_two_columns, quit_with_error, scientific};
use crate::quickhist::quickhist_beta;
use crate::settings::{MIN_MEAN_READ_IDENTITY, MIN_MEAN_READ_QSCORE};


/// With two --identity values we draw a qscore from a normal distribution. With three we
/// draw an identity from a scaled beta distribution, unless all reads have the same identity.
pub enum Identities {
    Constant(f64),
    Normal(Normal<f64>),
    Beta { mean: f64, max: f64, stdev: f64, a: f64, b: f64, distribution: Beta<f64> },
}

impl Identities {
    pub fn new(text: &str) -> Self {
        match *parse_values(text, "identity").as_slice() {
            [mean, stdev] => {
                if mean <= MIN_MEAN_READ_QSCORE {
                    quit_with_error(&format!("mean read qscore must be greater than {}",
                                             MIN_MEAN_READ_QSCORE));
                }
                if stdev < 0.0 {
                    quit_with_error("read qscore stdev cannot be negative");
                }
                Self::Normal(Normal::new(mean, stdev).unwrap())
            }
            [mean, max, stdev] => {
                for (label, value) in [("mean", mean), ("max", max)] {
                    if value > 100.0 {
                        quit_with_error(&format!("{label} read identity cannot be more than 100"));
                    }
                    if value <= MIN_MEAN_READ_IDENTITY {
                        quit_with_error(&format!("{label} read identity must be greater than {}",
                                                 MIN_MEAN_READ_IDENTITY));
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
                let distribution = Beta::new(a, b).unwrap();
                Self::Beta { mean: mean / 100.0, max: max / 100.0, stdev: stdev / 100.0,
                             a, b, distribution }
            }
            _ => quit_with_error("--identity requires 2 or 3 comma-separated values"),
        }
    }

    pub fn print_summary(&self) {
        match *self {
            Self::Constant(value) => {
                eprintln!("\nUsing a constant read identity of {:?}%", value * 100.0)
            }
            Self::Normal(normal) if normal.std_dev() == 0.0 => {
                eprintln!("\nUsing a constant read qscore of {:?}", normal.mean())
            }
            Self::Normal(normal) => {
                eprintln!("\nGenerating read qscores from a normal distribution:");
                eprintln!("  mean  = {:>3}", float_to_str(normal.mean()));
                eprintln!("  stdev = {:>3}", float_to_str(normal.std_dev()));
            }
            Self::Beta { mean, max, stdev, a, b, .. } => {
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

    pub fn get_identity(&self, rng: &mut impl Rng) -> f64 {
        loop {
            let identity = match *self {
                Self::Constant(value) => value,
                Self::Beta { max, distribution, .. } => max * rng.sample(distribution),
                Self::Normal(normal) => {
                    let qscore = if normal.std_dev() == 0.0 {
                        normal.mean()
                    } else {
                        rng.sample(normal)
                    };
                    1.0 - 10.0_f64.powf(-qscore / 10.0)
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
    use crate::random::rng_for_stream;

    #[test]
    fn test_constant_modes_and_rng_state() {
        let mut rng = rng_for_stream(1, 0);
        assert_eq!(Identities::new("91,91,3").get_identity(&mut rng), 0.91);
        assert_eq!(Identities::new("92,95,0").get_identity(&mut rng), 0.92);
        assert_eq!(Identities::new("20,0").get_identity(&mut rng), 0.99);
        assert_eq!(rng.get_word_pos(), 0);
    }

    #[test]
    fn test_normal_qscores() {
        let identities = Identities::new("20,3");
        let mut rng = rng_for_stream(42, 0);
        let scores: Vec<_> = (0..10_000).map(|_| {
            -10.0 * (1.0 - identities.get_identity(&mut rng)).log10()
        }).collect();
        let mean = scores.iter().sum::<f64>() / scores.len() as f64;
        let variance = scores.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / scores.len() as f64;
        assert!((mean - 20.0).abs() < 0.2);
        assert!((variance.sqrt() - 3.0).abs() < 0.2);
    }

    #[test]
    fn test_beta_distribution() {
        let identities = Identities::new("95,99,2.5");
        let mut rng = rng_for_stream(42, 0);
        let samples: Vec<_> = (0..10_000).map(|_| identities.get_identity(&mut rng)).collect();
        assert!(samples.iter().all(|&x| (0.0..=0.99).contains(&x)));
        let mean = samples.iter().sum::<f64>() / samples.len() as f64;
        let variance = samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / samples.len() as f64;
        assert!((mean - 0.95).abs() < 0.002);
        assert!((variance.sqrt() - 0.025).abs() < 0.002);
    }

    #[test]
    #[should_panic(expected = "mean read qscore must be greater than 5")]
    fn test_minimum_mean_qscore() {
        Identities::new("5,0");
    }

    #[test]
    #[should_panic(expected = "mean read identity must be greater than 50")]
    fn test_minimum_mean_identity() {
        Identities::new("50,95,0");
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
