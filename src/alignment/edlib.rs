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
    } else if n <= WIDTH && m <= WIDTH {
        short_traceback(query, target, out);
    } else if m == 1 || (20 * n.div_ceil(WIDTH) + 8) * m < 1 << 20 {
        // Keep Edlib's *original* memory estimate. Changing this threshold
        // changes which tied path wins, even though our cells are smaller.
        traceback(query, target, distance, out);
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
// Only the last active block needs the signed difference.
#[derive(Clone, Copy)]
struct Carry {
    plus: u64,
    minus: u64,
}

impl Carry {
    const INITIAL: Self = Self { plus: 1, minus: 0 };

    fn delta(self) -> isize {
        self.plus as isize - self.minus as isize
    }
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
    fn new(query: impl ExactSizeIterator<Item = u8>) -> Self {
        let width = query.len().div_ceil(WIDTH);
        let mut offsets = [0; 256];
        let mut masks = vec![0; width];
        for (i, byte) in query.enumerate() {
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


/// A path costing at most limit must pay the length difference in gaps. Each
/// additional excursion from the diagonal needs a gap in each direction.
/// Round outwards to whole blocks so *all* tied optima remain available.
struct Band {
    above: usize,
    below: usize,
}

impl Band {
    fn new(n: usize, m: usize, limit: usize) -> Self {
        let slack = (limit - n.abs_diff(m)) / 2;
        Self { above: slack + m.saturating_sub(n), below: slack + n.saturating_sub(m) }
    }

    // j is the zero-based target byte, so the current DP column is j + 1.
    fn blocks(&self, j: usize, width: usize) -> Range<usize> {
        let start = j.saturating_sub(self.above) / WIDTH;
        let end = (j + 1 + self.below).div_ceil(WIDTH).min(width);
        start..end
    }
}


// Model loading makes many tiny alignments. A single block and stack storage
// suffice, and we can use the same tie-breaking code as for longer inputs.
fn short_traceback(query: &[u8], target: &[u8], out: &mut Vec<u8>) {
    let mut masks = [0u64; 256];
    for (i, &byte) in query.iter().enumerate() {
        masks[byte as usize] |= 1 << i;
    }
    let mut block = Block::INITIAL;
    let mut moves = [(0, 0); WIDTH];
    for (slot, &byte) in moves.iter_mut().zip(target) {
        let (left, _) = block.advance(masks[byte as usize], Carry::INITIAL);
        *slot = (block.plus, left);
    }
    trace(query, target, out, |j, _| moves[j]);
}


fn traceback(query: &[u8], target: &[u8], distance: Option<usize>, out: &mut Vec<u8>) {
    let (n, m) = (query.len(), target.len());
    let width = n.div_ceil(WIDTH);
    let profile = Profile::new(query.iter().copied());
    let mut column = vec![Block::INITIAL; width];
    let mut offsets = Vec::with_capacity(m);
    let mut moves = Vec::new();
    // For standalone recalibration windows, try a budget of one edit per
    // eight bases. A smaller band often needs a second pass on noisy reads.
    let mut limit = distance.unwrap_or_else(|| n.abs_diff(m).max(n.max(m) / 8).max(WIDTH));
    loop {
        let band = Band::new(n, m, limit);
        // Count unvisited rows as vertical gaps until their blocks become active.
        let mut bottom = (width * WIDTH) as isize;
        moves.reserve(width.min(limit.div_ceil(WIDTH) + 1) * m);
        for (j, &byte) in target.iter().enumerate() {
            let range = band.blocks(j, width);
            // Store only the active blocks. Offset the column so the trace
            // can still use absolute block indices.
            offsets.push(moves.len() - range.start);
            let mut carry = Carry::INITIAL;
            let masks = profile.get(byte, range.clone());
            for (block, &mask) in column[range].iter_mut().zip(masks) {
                let (left, next) = block.advance(mask, carry);
                moves.push((block.plus, left));
                carry = next;
            }
            bottom += carry.delta();
        }

        // Recursive calls already know the exact distance. For a standalone
        // alignment, remove the padded rows and retry if the band was too narrow.
        let padding = !(u64::MAX >> (width * WIDTH - n));
        let last = column[width - 1];
        let score = (bottom - (last.plus & padding).count_ones() as isize
                            + (last.minus & padding).count_ones() as isize) as usize;
        if score <= limit {
            debug_assert!(distance.is_none_or(|d| d == score));
            break;
        }
        limit = score;
        column.fill(Block::INITIAL);
        offsets.clear();
        moves.clear();
    }

    trace(query, target, out, |j, b| moves[offsets[j] + b]);
}


fn trace(query: &[u8], target: &[u8], out: &mut Vec<u8>,
         masks: impl Fn(usize, usize) -> (u64, u64)) {
    // Trace from the end, preferring up, then left, then diagonal.
    let start = out.len();
    let (mut i, mut j) = (query.len(), target.len());
    while i > 0 && j > 0 {
        let (up, left) = masks(j - 1, (i - 1) / WIDTH);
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
    let forward = Profile::new(query.iter().copied());
    let backward = Profile::new(query.iter().rev().copied());
    let mut limit = distance.unwrap_or(n.abs_diff(m).max(WIDTH));
    loop {
        let band = Band::new(n, m, limit);
        let first = left.len().saturating_sub(band.above);
        let last = (left.len() + band.below).min(n);
        let (blocks, front, back) = midpoint_columns(&forward, &backward, left, right, n, &band);
        let a = scores(&blocks, 0, front, first, last);
        let b = scores(&blocks, 1, back, n - last, n - first);

        // The backward column runs in reverse. Its first entry is for row last.
        let interior = first.max(1)..=last.min(n - 1);
        let rows = interior.chain((first == 0).then_some(0)).chain((last == n).then_some(n));
        let row = rows.min_by_key(|&r| a[r - first] + b[last - r]).unwrap();
        let (a, b) = (a[row - first], b[last - row]);
        if a + b <= limit {
            debug_assert!(distance.is_none_or(|d| d == a + b));
            return (row, a, b);
        }
        // Only the root needs to discover the distance. Even a narrow band
        // gives a feasible path, so its cost bounds the next pass.
        limit = a + b;
    }
}


/// Process the two independent directions together. Each block must wait for
/// the previous carry, but the CPU can advance the other direction meanwhile.
fn midpoint_columns(forward: &Profile, backward: &Profile, left: &[u8], right: &[u8],
                    n: usize, band: &Band) -> (Vec<[Block; 2]>, isize, isize) {
    let width = n.div_ceil(WIDTH);
    let mut blocks = vec![[Block::INITIAL; 2]; width];
    let mut front = 0;
    let mut back = 0;
    for (j, (&x, &y)) in left.iter().zip(right.iter().rev()).enumerate() {
        let range = band.blocks(j, width);
        let a = forward.get(x, range.clone());
        let b = backward.get(y, range.clone());
        let mut f = Carry::INITIAL;
        let mut r = Carry::INITIAL;
        for ([u, v], (&ma, &mb)) in blocks[range].iter_mut().zip(a.iter().zip(b)) {
            (_, f) = u.advance(ma, f);
            (_, r) = v.advance(mb, r);
        }
        front += f.delta();
        back += r.delta();
    }
    // For odd target lengths the right half has one more column.
    if right.len() > left.len() {
        let range = band.blocks(left.len(), width);
        let masks = backward.get(right[0], range.clone());
        let mut carry = Carry::INITIAL;
        for (pair, &mask) in blocks[range].iter_mut().zip(masks) {
            (_, carry) = pair[1].advance(mask, carry);
        }
        back += carry.delta();
    }
    (blocks, front, back)
}


/// Adding a new block extends the previous column downward with 64 gaps.
/// Thus the bottom score is the number of rows plus the accumulated carries.
/// Recover just the eligible split rows from the vertical differences.
fn scores(blocks: &[[Block; 2]], side: usize, delta: isize,
          first: usize, last: usize) -> Vec<usize> {
    let end = last.div_ceil(WIDTH);
    let mut score = (end * WIDTH).checked_add_signed(delta).unwrap();
    let mut result = vec![0; last - first + 1];
    for b in (first / WIDTH..end).rev() {
        let block = blocks[b][side];
        for bit in (0..WIDTH).rev() {
            let row = b * WIDTH + bit + 1;
            if row <= first {
                break;
            }
            if row <= last {
                result[row - first] = score;
            }
            score = score + ((block.minus >> bit) & 1) as usize
                          - ((block.plus >> bit) & 1) as usize;
        }
    }
    result[0] = score;
    result
}
