// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

//! MT19937 with the two seed initialisations used by Badread v0.4.2.
//! The standard scalar seed and single-word array seed are different even
//! for zero. All recurrence arithmetic is modulo 2^32.

const N: usize = 624;


pub(super) struct Mt19937 {
    state: [u32; N],
    cursor: usize,
}

impl Mt19937 {
    /// NumPy seeds the generator with a single integer.
    pub(super) fn numpy(seed: u32) -> Self {
        let mut state = [0; N];
        state[0] = seed;
        for i in 1..N {
            state[i] = mix(state[i - 1], 1812433253).wrapping_add(i as u32);
        }
        Self { state, cursor: N }
    }

    /// CPython uses the array initialisation routine even when the seed fits in one word.
    pub(super) fn python(seed: u32) -> Self {
        let mut rng = Self::numpy(19650218);
        let state = &mut rng.state;
        let mut i = 1;
        for step in 0..2 * N - 1 {
            state[i] = if step < N {
                (state[i] ^ mix(state[i - 1], 1664525)).wrapping_add(seed)
            } else {
                (state[i] ^ mix(state[i - 1], 1566083941)).wrapping_sub(i as u32)
            };
            i += 1;
            if i == N {
                state[0] = state[N - 1];
                i = 1;
            }
        }
        state[0] = 1 << 31;
        rng
    }

    fn twist(&mut self) {
        for i in 0..N {
            let joined = (self.state[i] & 0x80000000) | (self.state[(i + 1) % N] & 0x7fffffff);
            let twist = if joined & 1 == 1 { 0x9908b0df } else { 0 };
            self.state[i] = self.state[(i + 397) % N] ^ (joined >> 1) ^ twist;
        }
        self.cursor = 0;
    }

    fn word(&mut self) -> u32 {
        if self.cursor == N {
            self.twist();
        }
        let mut x = self.state[self.cursor];
        self.cursor += 1;
        x ^= x >> 11;
        x ^= (x << 7) & 0x9d2c5680;
        x ^= (x << 15) & 0xefc60000;
        x ^ (x >> 18)
    }

    pub(super) fn uniform(&mut self) -> f64 {
        let high = u64::from(self.word() >> 5);
        let low = u64::from(self.word() >> 6);
        ((high << 26) | low) as f64 / (1u64 << 53) as f64
    }

    // CPython fills least significant words first. Keep the high bits of
    // the final word if the request isn't a multiple of 32.
    pub(super) fn bits(&mut self, count: u32) -> u128 {
        let mut result = 0;
        for shift in (0..count).step_by(32) {
            let take = (count - shift).min(32);
            result |= u128::from(self.word() >> (32 - take)) << shift;
        }
        result
    }
}


fn mix(word: u32, factor: u32) -> u32 {
    (word ^ (word >> 30)).wrapping_mul(factor)
}
