// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

//! Edlib 1.3.9 global traceback semantics, implemented with Myers' bit
//! vectors and Hirschberg recursion. See LICENSE-edlib in this directory.

use std::ops::Range;


const WIDTH: usize = u64::BITS as usize;


pub(super) fn path(query: &[u8], target: &[u8]) -> Vec<u8> {
    let mut result = Vec::with_capacity(query.len().max(target.len()));
    append(query, target, None, &mut result);
    result
}


fn append(query: &[u8], target: &[u8], distance: Option<usize>, out: &mut Vec<u8>) {
    let (n, m) = (query.len(), target.len());
    if n == 0 || m == 0 {
        let gap = if n == 0 { b'D' } else { b'I' };
        out.resize(out.len() + n + m, gap);
    } else if query == target {
        out.resize(out.len() + n, b'=');
    } else if m == 1 || (20 * n.div_ceil(WIDTH) + 8) * m < 1 << 20 {
        // Keep Edlib's *original* memory estimate. Changing this threshold
        // changes which tied path wins, even though our cells are smaller.
        traceback(query, target, out);
    } else {
        let (left, right) = target.split_at(m / 2);
        let (row, left_dist, right_dist) = split(query, left, right, distance);
        append(&query[..row], left, Some(left_dist), out);
        append(&query[row..], right, Some(right_dist), out);
    }
}


/// Each bit describes the vertical score difference from the row above.
/// The leftmost column has differences +1 everywhere.
#[derive(Clone, Copy)]
struct Block {
    plus: u64,
    minus: u64,
}


// The horizontal score change across a block boundary is -1, 0 or +1.
// Keep its two bits separate so the next block can use them directly.
// Only scores() needs their signed difference.
#[derive(Clone, Copy)]
struct Carry {
    plus: u64,
    minus: u64,
}

impl Carry {
    const INITIAL: Self = Self { plus: 1, minus: 0 };
}


impl Block {
    const INITIAL: Self = Self { plus: u64::MAX, minus: 0 };

    /// Advance 64 rows by one column. Return the horizontal +1 mask
    /// (needed by traceback) and the boundary difference for the next block.
    #[inline]
    fn advance(&mut self, matches: u64, incoming: Carry) -> (u64, Carry) {
        let vertical = matches | self.minus;
        let equal = matches | incoming.minus;
        let propagate = (equal & self.plus).wrapping_add(self.plus) ^ self.plus;
        let horizontal = equal | propagate;
        let plus = self.minus | !(horizontal | self.plus);
        let minus = self.plus & horizontal;
        debug_assert_eq!(plus & minus, 0);
        let carry = Carry {
            plus: plus >> 63,
            minus: minus >> 63,
        };
        let p = (plus << 1) | incoming.plus;
        let m = (minus << 1) | incoming.minus;
        self.plus = m | !(vertical | p);
        self.minus = p & vertical;
        (plus, carry)
    }
}


/// One contiguous row of masks per distinct query byte. Slot zero is
/// shared by all bytes absent from the query.
struct Profile {
    offsets: [usize; 256],
    masks: Vec<u64>,
}

impl Profile {
    fn new(query: &[u8]) -> Self {
        let width = query.len().div_ceil(WIDTH);
        let mut offsets = [0; 256];
        let mut masks = vec![0; width];
        for (i, &byte) in query.iter().enumerate() {
            let offset = &mut offsets[byte as usize];
            if *offset == 0 {
                *offset = masks.len();
                masks.resize(*offset + width, 0);
            }
            masks[*offset + i / WIDTH] |= 1 << (i % WIDTH);
        }
        Self { offsets, masks }
    }

    fn get(&self, byte: u8, range: Range<usize>) -> &[u64] {
        let offset = self.offsets[byte as usize];
        &self.masks[offset + range.start..offset + range.end]
    }
}


fn traceback(query: &[u8], target: &[u8], out: &mut Vec<u8>) {
    let width = query.len().div_ceil(WIDTH);
    let profile = Profile::new(query);
    let mut column = vec![Block::INITIAL; width];
    let mut moves = Vec::with_capacity(width * target.len());
    for &byte in target {
        let mut carry = Carry::INITIAL;
        for (block, &mask) in column.iter_mut().zip(profile.get(byte, 0..width)) {
            let (left, next) = block.advance(mask, carry);
            moves.push((block.plus, left));
            carry = next;
        }
    }

    // Trace from the end, preferring up, then left, then diagonal.
    let start = out.len();
    let (mut i, mut j) = (query.len(), target.len());
    while i > 0 && j > 0 {
        let (up, left) = moves[(j - 1) * width + (i - 1) / WIDTH];
        let bit = 1 << ((i - 1) % WIDTH);
        if up & bit != 0 {
            out.push(b'I');
            i -= 1;
        } else if left & bit != 0 {
            out.push(b'D');
            j -= 1;
        } else {
            i -= 1;
            j -= 1;
            out.push(if query[i] == target[j] { b'=' } else { b'X' });
        }
    }
    out.resize(out.len() + i, b'I');
    out.resize(out.len() + j, b'D');
    out[start..].reverse();
}


/// Find the query split for a fixed target midpoint. The first interior
/// optimum wins. Edlib considers row zero and the last row only afterwards.
fn split(query: &[u8], left: &[u8], right: &[u8],
         distance: Option<usize>) -> (usize, usize, usize) {
    let n = query.len();
    let m = left.len() + right.len();
    let reversed_query: Vec<_> = query.iter().rev().copied().collect();
    let reversed_right: Vec<_> = right.iter().rev().copied().collect();
    let delta = n.abs_diff(m);
    let mut limit = distance.unwrap_or_else(|| delta.max(n.max(m) / 16).max(WIDTH));
    loop {
        // A path costing at most limit can spend at most this many extra
        // pairs of insertion/deletion steps beyond the length difference.
        let slack = (limit - delta) / 2;
        let above = slack + m.saturating_sub(n);
        let below = slack + n.saturating_sub(m);
        let forward = scores(query, left, above, below);
        let backward = scores(&reversed_query, &reversed_right, above, below);
        let rows = (1..n).chain([0, n]);
        let row = rows.min_by_key(|&r| forward[r] + backward[n - r]).unwrap();
        let (a, b) = (forward[row], backward[n - row]);
        if a + b <= limit {
            debug_assert!(distance.is_none_or(|d| d == a + b));
            return (row, a, b);
        }
        // Only the first split needs to discover the distance.
        limit *= 2;
    }
}


/// Banded last-column scores for a prefix of the target. Skipped cells
/// cannot participate in a path within the current edit budget.
fn scores(query: &[u8], target: &[u8], above: usize, below: usize) -> Vec<usize> {
    let n = query.len();
    let width = n.div_ceil(WIDTH);
    let profile = Profile::new(query);
    let mut blocks = vec![Block::INITIAL; width];
    // Score at the bottom of each block, including padded rows.
    let mut bottom: Vec<_> = (1..=width).map(|b| (b * WIDTH) as isize).collect();
    let mut end = below.min(n).div_ceil(WIDTH);
    let mut start = 0;
    for (j, &byte) in target.iter().enumerate() {
        start = j.saturating_sub(above) / WIDTH;
        let next_end = (j + 1 + below).min(n).div_ceil(WIDTH);
        if next_end > end && end > 0 {
            // Entering a new block extends the previous column downward.
            bottom[end] = bottom[end - 1] + WIDTH as isize;
        }
        end = next_end;
        let mut carry = Carry::INITIAL;
        let masks = profile.get(byte, start..end);
        let active = blocks[start..end].iter_mut().zip(&mut bottom[start..end]);
        for ((block, score), &mask) in active.zip(masks) {
            (_, carry) = block.advance(mask, carry);
            *score += carry.plus as isize - carry.minus as isize;
        }
    }

    let mut result = vec![usize::MAX / 2; n + 1];
    result[0] = target.len();
    for b in start..end {
        let mut score = bottom[b];
        let block = blocks[b];
        for bit in (0..WIDTH).rev() {
            let row = b * WIDTH + bit + 1;
            if row <= n {
                result[row] = score as usize;
            }
            score -= ((block.plus >> bit) & 1) as isize;
            score += ((block.minus >> bit) & 1) as isize;
        }
    }
    result
}
