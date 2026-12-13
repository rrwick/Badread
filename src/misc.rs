// Shared file readers and small helpers used by all three commands.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use flate2::read::MultiGzDecoder;
use indexmap::IndexMap;
use rand::{Rng, RngExt};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;


#[cfg(not(test))]
pub fn quit_with_error(text: &str) -> ! {
    eprintln!("Error: {text}");
    std::process::exit(1);
}


#[cfg(test)]
pub fn quit_with_error(text: &str) -> ! {
    panic!("{text}")
}


/// Detect compression by the file contents, including for extensionless model files.
fn open_file(path: &Path) -> Box<dyn BufRead> {
    let file = File::open(path).unwrap_or_else(|e| {
        quit_with_error(&format!("could not open {}: {e}", path.display()))
    });
    let mut reader = BufReader::new(file);
    let prefix = reader.fill_buf().unwrap_or_else(|e| quit_with_error(&e.to_string()));
    if prefix.starts_with(b"\x1f\x8b\x08") {
        Box::new(BufReader::new(MultiGzDecoder::new(reader)))
    } else if prefix.starts_with(b"BZh") {
        quit_with_error("cannot use bzip2 format - use gzip instead");
    } else if prefix.starts_with(b"PK\x03\x04") {
        quit_with_error("cannot use zip format - use gzip instead");
    } else {
        Box::new(reader)
    }
}


pub fn file_lines(path: &Path) -> impl Iterator<Item = String> {
    open_file(path).lines().map(move |line| {
        line.unwrap_or_else(|e| quit_with_error(&format!("could not read {}: {e}", path.display())))
    })
}


// Keep model names, CLI validation and embedded files in sync.
struct BuiltIn {
    name: &'static str,
    error: &'static [u8],
    qscore: &'static [u8],
}


macro_rules! model {
    ($name:literal) => {
        BuiltIn {
            name: $name,
            error: include_bytes!(concat!("../models/error_models/", $name, ".gz")),
            qscore: include_bytes!(concat!("../models/qscore_models/", $name, ".gz")),
        }
    };
}


const MODELS: &[BuiltIn] = &[model!("nanopore2018"), model!("nanopore2020"), model!("nanopore2023"),
                             model!("pacbio2016"), model!("pacbio2021")];


#[derive(Clone, Copy, PartialEq)]
pub enum ModelKind {
    Error,
    Qscore,
}

impl ModelKind {
    fn label(self) -> &'static str {
        match self {
            Self::Error  => "error",
            Self::Qscore => "qscore",
        }
    }

    pub fn check(self, name: &str) {
        let mut names = vec!["random"];
        if self == Self::Qscore {
            names.push("ideal");
        }
        names.extend(MODELS.iter().map(|m| m.name));
        if !names.contains(&name) && !Path::new(name).is_file() {
            let choices = names.join("', '");
            quit_with_error(&format!("{name} is not a file\n  --{}_model must be from \
                                      ['{choices}'] or a filename",
                                     self.label()));
        }
    }

    pub fn lines(self, name: &str) -> impl Iterator<Item = String> {
        let label = self.label();
        let reader: Box<dyn BufRead> = if let Some(model) = MODELS.iter().find(|m| m.name == name) {
            eprintln!("\nLoading built-in {label} model: {name}");
            let bytes = match self {
                Self::Error  => model.error,
                Self::Qscore => model.qscore,
            };
            Box::new(BufReader::new(MultiGzDecoder::new(bytes)))
        } else {
            eprintln!("\nLoading {label} model from {name}");
            open_file(Path::new(name))
        };
        reader.lines().map(move |line| {
            line.unwrap_or_else(|e| quit_with_error(&format!("could not read {name}: {e}")))
        })
    }
}


#[derive(Debug, PartialEq)]
pub struct Contig {
    pub sequence: Vec<u8>,
    pub depth: f64,
    pub circular: bool,
    pub hairpin_left: bool,
    pub hairpin_right: bool,
}

impl Contig {
    fn new(header: &str) -> Self {
        let lower = header.to_ascii_lowercase();
        let depth = lower.split_once("depth=").and_then(|(_, value)| {
            let number = value.split(|c: char| !c.is_ascii_digit() && c != '.').next()?;
            number.parse().ok()
        }).unwrap_or(1.0);
        Self {
            sequence: Vec::new(),
            depth,
            circular: lower.contains("circular=true"),
            hairpin_left: lower.contains("hairpin_left=true"),
            hairpin_right: lower.contains("hairpin_right=true"),
        }
    }
}


// Contig order determines the mapping from weighted random draws to contigs.
pub type Reference = IndexMap<String, Contig>;


pub fn load_fasta(path: &Path) -> Reference {
    let mut contigs = Reference::new();
    let mut current = None;
    for line in file_lines(path) {
        let line = line.trim();
        if let Some(header) = line.strip_prefix('>') {
            let name = header.split_whitespace().next()
                             .unwrap_or_else(|| quit_with_error("missing FASTA name"));
            let (index, previous) = contigs.insert_full(name.to_owned(), Contig::new(header));
            if previous.is_some() {
                quit_with_error(&format!("duplicate FASTA name: {name}"));
            }
            current = Some(index);
        } else if let Some(i) = current {
            contigs[i].sequence.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if contigs.is_empty() {
        quit_with_error(&format!("{} is not FASTA format", path.display()));
    }
    contigs
}


#[derive(Debug, PartialEq)]
pub struct Read {
    pub sequence: Vec<u8>,
    pub qualities: Vec<u8>,
}


pub fn load_fastq(path: &Path) -> HashMap<String, Read> {
    if !path.is_file() {
        quit_with_error(&format!("could not find {}", path.display()));
    }
    let mut lines = file_lines(path).peekable();
    if !lines.peek().is_some_and(|line| line.starts_with('@')) {
        quit_with_error(&format!("{} is not FASTQ format", path.display()));
    }
    eprint!("Loading reads");
    let mut reads = HashMap::new();
    while let Some(line) = lines.next() {
        let Some(header) = line.trim().strip_prefix('@') else { continue };
        let name = header.split_whitespace().next()
                         .unwrap_or_else(|| quit_with_error("missing FASTQ name"));
        let mut next = || {
            lines.next()
                 .unwrap_or_else(|| quit_with_error(&format!("incomplete FASTQ record for {name}")))
        };
        let sequence = next().trim().to_ascii_uppercase().into_bytes();
        if !next().starts_with('+') {
            eprintln!();
            quit_with_error(&format!("expected '+' line for FASTQ read {name}"));
        }
        let qualities = next().trim().as_bytes().to_vec();
        if sequence.len() != qualities.len() {
            eprintln!();
            quit_with_error(&format!("FASTQ read {name} has {} bases and {} quality scores",
                                     sequence.len(), qualities.len()));
        }
        if reads.insert(name.to_owned(), Read { sequence, qualities }).is_some() {
            eprintln!();
            quit_with_error(&format!("duplicate FASTQ name: {name}"));
        }
        if reads.len().is_multiple_of(1000) {
            eprint!(".");
        }
    }
    eprintln!();
    reads
}


pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&base| match base {
        b'A' => b'T',
        b'T' => b'A',
        b'G' => b'C',
        b'C' => b'G',
        b'a' => b't',
        b't' => b'a',
        b'g' => b'c',
        b'c' => b'g',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'r' => b'y',
        b'y' => b'r',
        b'k' => b'm',
        b'm' => b'k',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        b'b' => b'v',
        b'v' => b'b',
        b'd' => b'h',
        b'h' => b'd',
        b'S' | b's' | b'W' | b'w' | b'N' | b'n' | b'.' | b'-' | b'?' => base,
        _ => b'N',
    }).collect()
}


pub fn only_acgt(seq: &[u8]) -> bool {
    seq.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}


/// Keep first-observation order for tied model counts. Copy the k-mer or CIGAR
/// only when we encounter it for the first time.
pub fn model_entry<'a, T: Default>(map: &'a mut IndexMap<Vec<u8>, T>, key: &[u8]) -> &'a mut T {
    match map.get_index_of(key) {
        Some(i) => &mut map[i],
        None    => map.entry(key.to_vec()).or_default(),
    }
}


pub fn get_random_base(rng: &mut impl Rng) -> u8 {
    b"ACGT"[rng.random_range(0..4)]
}


pub fn get_random_sequence(length: usize, rng: &mut impl Rng) -> Vec<u8> {
    (0..length).map(|_| get_random_base(rng)).collect()
}


pub fn with_commas(value: usize) -> String {
    let digits = value.to_string();
    let mut text = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            text.push(',');
        }
        text.push(c);
    }
    text
}


pub fn float_to_str(value: f64) -> String {
    if value.fract() == 0.0 {
        format!("{value:.0}")
    } else {
        format!("{value:.1}")
    }
}


pub fn scientific(value: f64) -> String {
    let formatted = format!("{value:.4e}");
    let (mantissa, exponent) = formatted.split_once('e').unwrap();
    format!("{mantissa}e{:+03}", exponent.parse::<i32>().unwrap())
}


pub fn print_in_two_columns(left: [String; 3], right: [String; 3]) {
    let width = left.iter().map(String::len).max().unwrap() + 6;
    for (left_text, right_text) in left.iter().zip(right) {
        eprintln!("{left_text:width$}{right_text}");
    }
}


pub fn parse_values(text: &str, option: &str) -> Vec<f64> {
    let invalid = || quit_with_error(&format!("could not parse --{option} values"));
    text.split(',').map(|s| {
        s.trim().parse::<f64>().ok().filter(|x| x.is_finite()).unwrap_or_else(invalid)
    }).collect()
}


pub fn parameters<const N: usize>(text: &str, option: &str) -> [f64; N] {
    parse_values(text, option).try_into().unwrap_or_else(|_| {
        quit_with_error(&format!("--{option} requires {N} comma-separated values"))
    })
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[should_panic(expected = "--glitches requires 3 comma-separated values")]
    fn test_extra_glitch_parameter() {
        parameters::<3>("10000,25,25,5", "glitches");
    }

    #[test]
    fn test_fasta_metadata_and_gzip() {
        let refs = load_fasta(Path::new("tests/data/test_ref_1.fasta"));
        assert_eq!(refs, load_fasta(Path::new("tests/data/test_ref_1.fasta.gz")));
        assert_eq!(refs.keys().next().unwrap(), "A");
        assert_eq!(refs["K"].depth, 1.23456);
        assert!(refs["D"].circular);
        assert!(!refs["H"].circular);
        let bad = load_fasta(Path::new("tests/data/test_ref_1_bad.fasta"));
        assert_eq!(bad["C"].depth, 1.0);
        let hairpins = load_fasta(Path::new("tests/data/hairpin.fasta"));
        assert!(hairpins["left"].hairpin_left && hairpins["right"].hairpin_right);
    }

    #[test]
    #[should_panic(expected = "duplicate FASTA name: contig_1")]
    fn test_duplicate_fasta_name() {
        load_fasta(Path::new("tests/data/duplicate_names.fasta"));
    }

    #[test]
    #[should_panic(expected = "cannot use bzip2")]
    fn test_reject_bzip() {
        load_fasta(Path::new("tests/data/test_ref_1.fasta.bz2"));
    }

    #[test]
    #[should_panic(expected = "cannot use zip")]
    fn test_reject_zip() {
        load_fasta(Path::new("tests/data/test_ref_1.fasta.zip"));
    }

    #[test]
    #[should_panic(expected = "could not read tests/data/test_bad_file")]
    fn test_invalid_utf8() {
        load_fasta(Path::new("tests/data/test_bad_file"));
    }

    #[test]
    #[should_panic(expected = "is not FASTA format")]
    fn test_invalid_fasta() {
        load_fasta(Path::new("tests/data/test_alignment.paf"));
    }

    #[test]
    #[should_panic(expected = "is not FASTQ format")]
    fn test_fasta_instead_of_fastq() {
        load_fastq(Path::new("tests/data/test_alignment_reads.fasta"));
    }

    #[test]
    #[should_panic(expected = "is not FASTQ format")]
    fn test_empty_fastq() {
        load_fastq(Path::new("tests/data/test_empty_file"));
    }

    #[test]
    #[should_panic(expected = "duplicate FASTQ name: read_1")]
    fn test_duplicate_fastq_name() {
        load_fastq(Path::new("tests/data/duplicate_names.fastq"));
    }

    #[test]
    #[should_panic(expected = "expected '+' line for FASTQ read read_2")]
    fn test_invalid_fastq_separator() {
        load_fastq(Path::new("tests/data/invalid_separator.fastq"));
    }

    #[test]
    #[should_panic(expected = "FASTQ read read_1 has 4 bases and 3 quality scores")]
    fn test_mismatched_fastq_lengths() {
        load_fastq(Path::new("tests/data/mismatched_lengths.fastq"));
    }

    #[test]
    fn test_fastq_blank_lines() {
        let reads = load_fastq(Path::new("tests/data/test_reads_1.fastq"));
        assert_eq!(reads.len(), 3);
        assert_eq!(reads, load_fastq(Path::new("tests/data/test_reads_2.fastq")));
    }

    #[test]
    fn test_complements() {
        let seq = b"ACGTNRYSWKMBDHV.-?acgtnryswkmbdhv";
        assert_eq!(reverse_complement(&reverse_complement(seq)), seq);
        assert_eq!(reverse_complement(b"AcG!"), b"NCgT");
    }
}
