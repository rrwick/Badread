// Hard-coded limits and model settings shared with v0.4.2.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

// Lower limits for the means supplied with --length and --identity.
pub const MIN_MEAN_READ_LENGTH: f64 = 100.0;
pub const MIN_MEAN_READ_IDENTITY: f64 = 50.0;
pub const MIN_MEAN_READ_QSCORE: f64 = 5.0;


// How often to check the estimated identity with an alignment (in changes), and how much of
// the fragment to align (in bases).
pub const ALIGNMENT_INTERVAL: usize = 25;
pub const ALIGNMENT_SIZE: usize = 1000;


// Each adapter gets an independent chance to appear at a chimera junction.
pub const CHIMERA_START_ADAPTER_CHANCE: f64 = 0.25;
pub const CHIMERA_END_ADAPTER_CHANCE: f64 = 0.25;


// Inclusive qscore ranges for the random model and the six ranks of the ideal model.
pub const RANDOM_QSCORES: (u8, u8) = (1, 20);
pub const IDEAL_QSCORES: [(u8, u8); 6] = [(1, 3), (4, 7), (8, 20), (21, 30), (31, 40), (41, 50)];
