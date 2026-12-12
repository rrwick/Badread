// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use sha2::{Digest, Sha256};

use super::{Random, Weights};

// macOS arm64 is the reference for intermediate libm results. Decisions,
// rounded lengths, uniform draws and FASTQ have no platform tolerance.
const REFERENCE_MATH: bool = cfg!(all(target_os = "macos", target_arch = "aarch64"));

#[test]
fn test_mixed_draws() {
    let weights = Weights::new(&[0.0, 0.12, 0.0, 0.59, 0.29]);
    let mut last_seed = None;
    let mut cases = 0;
    let mut rng = Random::new(0);
    for line in include_str!("../../tests/data/phase2.tsv").lines() {
        let mut fields = line.split('\t');
        let kind = fields.next().unwrap();
        if !matches!(kind, "python" | "numpy") {
            continue;
        }
        let seed = fields.next().unwrap().parse().unwrap();
        if last_seed != Some(seed) {
            rng = Random::new(seed);
            last_seed = Some(seed);
        }
        macro_rules! check {
            ($draw:expr, $ty:ty) => {
                assert_eq!($draw, fields.next().unwrap().parse::<$ty>().unwrap(), "{} (seed {})",
                           stringify!($draw), seed)
            };
        }
        if kind == "python" {
            check!(rng.uniform(), f64);
            for len in [1, 4, 7, 10001] {
                check!(rng.index(len), usize);
            }
            check!(rng.weighted_index(&weights), usize);
            check!(rng.read_id(), u128);
        } else {
            for actual in [rng.normal(20.0, 3.0), rng.gamma(1.5, 1234.5), rng.beta(1.2, 0.8),
                           rng.normal(1.0, 0.0), rng.gamma(0.7, 2.0), rng.beta(0.4, 0.6),
                           rng.gamma(1.0, 10.0), rng.beta(1.0, 1.0), rng.beta(0.0001, 0.0001),
                           rng.normal(0.0, 1.0)] {
                let expected: f64 = fields.next().unwrap().parse().unwrap();
                if REFERENCE_MATH {
                    assert_eq!(actual.to_bits(), expected.to_bits(), "seed {seed}");
                } else {
                    assert!((actual - expected).abs() <= 1e-13 * expected.abs().max(1.0),
                            "seed {seed}: {actual} vs {expected}");
                }
            }
            for p in [0.0001, 0.04, 1.0 / 3.0, 0.5, 1.0] {
                check!(rng.geometric(p), usize);
            }
        }
        assert!(fields.next().is_none());
        cases += 1;
    }
    assert_eq!(cases, 32);
}

#[test]
fn test_long_streams() {
    let mut cases = 0;
    let data = include_str!("../../tests/data/phase2.tsv");
    for line in data.lines().filter(|line| line.starts_with("streams\t")) {
        let fields: Vec<_> = line.split('\t').collect();
        let mut rng = Random::new(fields[1].parse().unwrap());
        let mut choices = Sha256::new();
        let mut lengths = Sha256::new();
        for _ in 0..100_000 {
            choices.update((rng.index(5) as u32).to_le_bytes());
            choices.update(rng.uniform().to_le_bytes());
            let sample = rng.gamma(225_000_000.0 / 169_000_000.0, 169_000_000.0 / 15000.0);
            lengths.update((sample.round_ties_even().max(1.0) as u64).to_le_bytes());
        }
        assert_eq!(format!("{:x}", choices.finalize()), fields[2]);
        assert_eq!(format!("{:x}", lengths.finalize()), fields[3]);
        let mut mixed = Sha256::new();
        let mut rounded = Sha256::new();
        for _ in 0..2048 {
            for draw in [rng.normal(20.0, 3.0), rng.gamma(0.7, 2.0), rng.gamma(4.0, 17.0),
                         rng.beta(0.4, 1.6), rng.beta(0.3, 0.9)] {
                mixed.update(draw.to_le_bytes());
                rounded.update(((draw * 1e8).round_ties_even() as i64).to_le_bytes());
            }
            let gap = (rng.geometric(0.01) as u64).to_le_bytes();
            mixed.update(gap);
            rounded.update(gap);
        }
        if REFERENCE_MATH {
            assert_eq!(format!("{:x}", mixed.finalize()), fields[4], "seed {}", fields[1]);
        }
        assert_eq!(format!("{:x}", rounded.finalize()), fields[5], "seed {}", fields[1]);
        cases += 1;
    }
    assert_eq!(cases, 4);
}
