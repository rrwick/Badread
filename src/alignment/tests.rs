// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use flate2::read::GzDecoder;
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{BufRead, BufReader};

use super::align;

#[test]
fn test_tied_paths_and_gaps() {
    assert_eq!(align(b"AC", b"CA"), b"D=I");
    assert_eq!(align(b"AAAA", b"AA"), b"==II");
    assert_eq!(align(b"AA", b"AAAA"), b"==DD");
    assert_eq!(align(b"AGT", b"ACT"), b"=X=");
    assert_eq!(align(b"", b"AC"), b"DD");
    assert_eq!(align(b"AC", b""), b"II");
    assert_eq!(align(b"", b""), b"");
}

#[test]
fn test_tied_gaps_across_blocks() {
    for n in [63, 64, 65, 127, 128, 129, 1000, 1024] {
        let short = vec![b'A'; n];
        let long = vec![b'A'; n + 1];
        let mut expected = vec![b'='; n];
        expected.push(b'I');
        assert_eq!(align(&long, &short), expected);
        expected[n] = b'D';
        assert_eq!(align(&short, &long), expected);
    }
}

#[test]
fn test_widen_band_for_shifted_match() {
    // The only long match is beyond the initial band. Exercise both direct
    // traceback and recursive splitting, with and without a partial last block.
    for n in [1000, 1024, 4096, 4097] {
        let query: Vec<_> = (0..n).map(|i| (i / 32) as u8).collect();
        let mut target = vec![255; 180];
        target.extend_from_slice(&query[..n - 180]);
        let mut expected = vec![b'D'; 180];
        expected.resize(n, b'=');
        expected.resize(n + 180, b'I');
        assert_eq!(align(&query, &target), expected);
        expected[..180].fill(b'I');
        expected[n..].fill(b'D');
        assert_eq!(align(&target, &query), expected);
    }
}

#[test]
fn test_word_boundaries_and_recursive_splits() {
    let mut cases = 0;
    let data = include_str!("../../tests/data/phase2.tsv");
    for row in data.lines().filter(|line| line.starts_with("alignment\t")) {
        let fields: Vec<_> = row.split('\t').collect();
        let sequence = |i: usize| -> Vec<u8> {
            fields[i + 2].bytes().cycle().take(fields[i].parse().unwrap()).collect()
        };
        let result = align(&sequence(1), &sequence(2));
        assert_eq!(format!("{:x}", Sha256::digest(result)), fields[5], "{row}");
        cases += 1;
    }
    assert_eq!(cases, 12);
}

#[test]
fn test_every_bundled_alternative() {
    let mut models = 0;
    let data = include_str!("../../tests/data/phase2.tsv");
    for row in data.lines().filter(|line| line.starts_with("model\t")) {
        let fields: Vec<_> = row.split('\t').collect();
        let name = fields[1];
        let file = File::open(format!("models/error_models/{name}.gz")).unwrap();
        let mut digest = Sha256::new();
        let mut count = 0;
        for line in BufReader::new(GzDecoder::new(file)).lines() {
            let line = line.unwrap();
            let interiors = line.split_terminator(';').map(|field| {
                let sequence = field.split_once(',').unwrap().0.as_bytes();
                &sequence[1..sequence.len() - 1]
            });
            let target = interiors.clone().next().unwrap();
            for query in interiors {
                digest.update(align(query, target));
                digest.update(b"\n");
                count += 1;
            }
        }
        assert_eq!(count, fields[2].parse::<usize>().unwrap());
        assert_eq!(format!("{:x}", digest.finalize()), fields[3], "{name}");
        models += 1;
    }
    assert_eq!(models, 5);
}

#[test]
fn test_extended_paf_cigar() {
    for text in ["3M1I1M1D1M", "1=1X1=1I1=1D1=", "1=1X1M1I1M1D1="] {
        let cigar = super::parse_cigar(text);
        let aligned = super::align_sequences(b"ACGTGA", b"123456", b"ATGGCA", &cigar, b'-');
        assert_eq!(aligned.read, b"ACGTG-A");
        assert_eq!(aligned.qualities, b"12345-6");
        assert_eq!(aligned.reference, b"ATG-GCA");
    }
}

#[test]
fn test_paf_orientation_and_limit() {
    let path = std::path::Path::new("tests/data/test_alignment.paf");
    assert_eq!(super::load_alignments(path, Some(1)).len(), 1);
    let rows = super::load_alignments(path, None);
    assert_eq!(rows.len(), 2);
    // v0.4.2 only checks the limit after reading a record.
    assert_eq!(super::load_alignments(path, Some(0)).len(), rows.len());
    assert_eq!(rows[0].cigar, [(798, b'M'), (1, b'I'), (639, b'M')]);
    assert_eq!(rows[1].cigar, [(265, b'M'), (1, b'D'), (863, b'M')]);
    let inputs = crate::ModelInputs {
        reference: "tests/data/test_alignment_ref.fasta".into(),
        reads: "tests/data/test_alignment_reads.fastq".into(),
        alignment: path.into(),
        max_alignments: None,
    };
    let records: Vec<_> = super::training_alignments(&inputs, b'-').collect();
    assert_eq!(records[0].reference[798], b'-');
    assert_eq!(records[1].read[265], b'-');
    assert_eq!(records[1].qualities[265], b'-');
    assert_eq!(records[1].reference.len(), 1129);
}

#[test]
fn test_paf_selects_best_before_filtering() {
    let row = |read, target, len, matches, score| {
        format!("{read}\t200\t0\t{len}\t+\t{target}\t200\t0\t{len}\t{matches}\t\
                 {len}\t60\tcg:Z:{len}M\tAS:i:{score}")
    };
    let lines = [row("a", "first", 200, 199, 50), row("b", "best", 200, 161, 60),
                 row("a", "tied", 200, 198, 50), row("b", "worse", 200, 198, 40),
                 row("c", "short", 100, 100, 60), row("d", "passing", 200, 195, 20),
                 row("d", "low_identity", 200, 160, 30)];
    let rows = super::select_alignments(lines.into_iter(), None);
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0].ref_name, "tied");
    assert_eq!(rows[1].ref_name, "best");
}

#[test]
#[should_panic(expected = "no alignment score")]
fn test_missing_score() {
    super::Alignment::new("r\t120\t0\t120\t+\tref\t120\t0\t120\t120\t120\t60\tcg:Z:120M");
}
