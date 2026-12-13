// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use rand::{SeedableRng, TryRng};
use rand::rngs::{ChaCha12Rng, SysRng};

use crate::misc::quit_with_error;


pub fn random_seed() -> u64 {
    SysRng.try_next_u64().unwrap_or_else(|e| {
        quit_with_error(&format!("could not get a random seed: {e}"))
    })
}


/// Stream zero is for setup. Each read attempt has its own stream, so it can be generated
/// in any order without depending on the draws made by earlier attempts.
pub fn rng_for_stream(seed: u64, stream: u64) -> ChaCha12Rng {
    let mut rng = ChaCha12Rng::seed_from_u64(seed);
    rng.set_stream(stream);
    rng
}


#[cfg(test)]
mod tests {
    use rand::RngExt;

    use super::*;

    #[test]
    fn test_independent_streams() {
        let draw = |stream| rng_for_stream(42, stream).random::<u128>();
        let expected = [draw(0), draw(1), draw(2)];
        assert_ne!(expected[0], expected[1]);
        assert_ne!(expected[1], expected[2]);
        for stream in [2, 0, 1, 2] {
            assert_eq!(draw(stream), expected[stream as usize]);
        }
    }
}
