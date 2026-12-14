// Reading PAF alignments for model training and aligning sequences during simulation.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use indexmap::IndexMap;
use std::ops::Range;
use std::path::Path;

use crate::ModelInputs;
use crate::misc::{file_lines, load_fasta, load_fastq, quit_with_error, reverse_complement};

mod edlib;


/// Return one byte per alignment column, in order. '=' and 'X' consume both
/// inputs, 'I' consumes only query and 'D' consumes only target.
pub fn align(query: &[u8], target: &[u8]) -> Vec<u8> {
    edlib::path(query, target)
}


pub fn identity_from_cigar(cigar: &[u8]) -> f64 {
    if cigar.is_empty() {
        return 0.0;
    }
    let matches = cigar.iter().filter(|&&op| op == b'=').count();
    matches as f64 / cigar.len() as f64
}


struct Alignment {
    read_name: String,
    read_range: Range<usize>,
    reverse: bool,
    ref_name: String,
    ref_range: Range<usize>,
    num_bases: usize,
    percent_identity: f64,
    score: i64,
    cigar: Vec<(usize, u8)>,
}


fn bad_paf() -> ! {
    quit_with_error("alignment file does not seem to be in PAF format")
}


impl Alignment {
    fn new(line: &str) -> Self {
        let fields: Vec<_> = line.trim().split('\t').collect();
        if fields.len() < 11 {
            bad_paf();
        }
        let number = |i: usize| fields[i].parse::<usize>().unwrap_or_else(|_| bad_paf());
        let tag = |prefix: &str| {
            fields.iter().rev().find_map(|field| field.strip_prefix(prefix))
        };
        let reverse = fields[4] == "-";
        let cigar = tag("cg:Z:").unwrap_or_else(|| quit_with_error("no CIGAR string found"));
        let mut cigar = parse_cigar(cigar);
        if reverse {
            cigar.reverse();
        }
        let score = tag("AS:i:").unwrap_or_else(|| quit_with_error("no alignment score"));
        let score = score.parse().unwrap_or_else(|_| bad_paf());
        let num_bases = number(10);
        if num_bases == 0 {
            bad_paf();
        }
        Self {
            read_name: fields[0].to_owned(),
            read_range: number(2)..number(3),
            reverse,
            ref_name: fields[5].to_owned(),
            ref_range: number(7)..number(8),
            num_bases,
            percent_identity: 100.0 * number(9) as f64 / num_bases as f64,
            score,
            cigar,
        }
    }
}


fn parse_cigar(text: &str) -> Vec<(usize, u8)> {
    let mut cigar = Vec::new();
    let mut length = 0usize;
    for op in text.bytes() {
        if op.is_ascii_digit() {
            length = length.checked_mul(10).and_then(|n| n.checked_add((op - b'0') as usize))
                           .unwrap_or_else(|| bad_paf());
        } else if matches!(op, b'M' | b'=' | b'X' | b'I' | b'D') && length > 0 {
            cigar.push((length, op));
            length = 0;
        } else {
            quit_with_error("expected a PAF CIGAR with M, =, X, I and D operations");
        }
    }
    if length != 0 || cigar.is_empty() {
        bad_paf();
    }
    cigar
}


fn load_alignments(path: &Path, limit: Option<usize>) -> Vec<Alignment> {
    select_alignments(file_lines(path), limit)
}


fn select_alignments(lines: impl Iterator<Item = String>, limit: Option<usize>) -> Vec<Alignment> {
    eprint!("Loading alignments");
    let mut best = IndexMap::<String, Alignment>::new();
    for (i, line) in lines.enumerate() {
        let alignment = Alignment::new(&line);
        // On a tie, Python's stable sort picks the last alignment. The read keeps its
        // original position in the file.
        if best.get(&alignment.read_name).is_none_or(|old| old.score <= alignment.score) {
            best.insert(alignment.read_name.clone(), alignment);
        }
        if (i + 1) % 1000 == 0 {
            eprint!(".");
        }
        if Some(i + 1) == limit {
            break;
        }
    }
    eprintln!();

    eprint!("Choosing best alignment per read");
    let mut passing = Vec::new();
    for alignment in best.into_values() {
        if alignment.num_bases > 100 && alignment.percent_identity > 80.0 {
            passing.push(alignment);
            if passing.len().is_multiple_of(1000) {
                eprint!(".");
            }
        }
    }
    eprintln!();
    passing
}


pub struct AlignedSequences {
    pub read: Vec<u8>,
    pub qualities: Vec<u8>,
    pub reference: Vec<u8>,
}


/// Both training commands use alignments in the read's orientation. Expand one at a time so
/// we don't keep a second, gapped copy of the entire read set.
pub fn training_alignments(inputs: &ModelInputs, gap: u8) -> impl Iterator<Item = AlignedSequences> {
    let refs = load_fasta(&inputs.reference);
    let reads = load_fastq(&inputs.reads);
    let alignments = load_alignments(&inputs.alignment, inputs.max_alignments);
    if alignments.is_empty() {
        quit_with_error("no usable alignments");
    }

    eprint!("Processing alignments");
    alignments.into_iter().enumerate().map(move |(i, alignment)| {
        let read = reads.get(&alignment.read_name)
                        .unwrap_or_else(|| missing_sequence("read", &alignment.read_name));
        let contig = refs.get(&alignment.ref_name)
                         .unwrap_or_else(|| missing_sequence("reference", &alignment.ref_name));
        let seq = read.sequence.get(alignment.read_range.clone()).unwrap_or_else(|| bad_paf());
        let qualities = read.qualities.get(alignment.read_range).unwrap_or_else(|| bad_paf());
        let reference = contig.sequence.get(alignment.ref_range).unwrap_or_else(|| bad_paf());
        let reverse;
        let reference = if alignment.reverse {
            reverse = reverse_complement(reference);
            &reverse[..]
        } else {
            reference
        };
        let aligned = align_sequences(seq, qualities, reference, &alignment.cigar, gap);
        if (i + 1).is_multiple_of(1000) {
            eprint!(".");
        }
        aligned
    })
}


fn missing_sequence(kind: &str, name: &str) -> ! {
    eprintln!();
    quit_with_error(&format!("could not find {kind} {name}\n\
                              are you sure your {kind} file and alignment file match?"))
}


fn align_sequences(mut seq: &[u8], mut qual: &[u8], mut reference: &[u8], cigar: &[(usize, u8)],
                   gap: u8) -> AlignedSequences {
    let mut result = AlignedSequences {
        read: Vec::with_capacity(seq.len()),
        qualities: Vec::with_capacity(seq.len()),
        reference: Vec::with_capacity(reference.len()),
    };
    for &(n, op) in cigar {
        if (op != b'D' && n > seq.len()) || (op != b'I' && n > reference.len()) {
            bad_paf();
        }
        if op == b'D' {
            result.read.extend(std::iter::repeat_n(gap, n));
            result.qualities.extend(std::iter::repeat_n(gap, n));
        } else {
            result.read.extend_from_slice(&seq[..n]);
            result.qualities.extend_from_slice(&qual[..n]);
            seq = &seq[n..];
            qual = &qual[n..];
        }
        if op == b'I' {
            result.reference.extend(std::iter::repeat_n(gap, n));
        } else {
            result.reference.extend_from_slice(&reference[..n]);
            reference = &reference[n..];
        }
    }
    if !seq.is_empty() || !reference.is_empty() {
        bad_paf();
    }
    result
}


#[cfg(test)]
mod tests;
