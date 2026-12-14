// The qscore_model command and the quality distributions used by simulate.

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
use rand::{Rng, RngExt};
use rand::distr::weighted::WeightedIndex;
use std::cmp::Reverse;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{self, Write};

use crate::QScoreModelArgs;
use crate::alignment::{AlignedSequences, align, identity_from_cigar, training_alignments};
use crate::misc::{ModelKind, model_entry, quit_with_error};
use crate::settings::{IDEAL_QSCORES, RANDOM_QSCORES};


pub fn qscore_model(args: QScoreModelArgs) {
    if args.k_size.is_multiple_of(2) {
        quit_with_error("qscore model k-mer size must be odd");
    }
    let mut overall = QScoreCounts::default();
    let mut per_cigar = IndexMap::new();
    for alignment in training_alignments(&args.inputs, b' ') {
        count_qscores(&alignment, args.k_size, args.max_del, &mut overall, &mut per_cigar);
    }
    eprintln!();

    let mut stdout = io::stdout().lock();
    let mut missing = vec!["=", "X", "I"];
    let mut print_counts = |name: &str, counts: &QScoreCounts| {
        missing.retain(|&op| op != name);
        writeln!(stdout, "{}", counts.model_line(name))
            .unwrap_or_else(|e| quit_with_error(&format!("could not write qscore model: {e}")));
    };
    print_counts("overall", &overall);

    // Keep first-observation order on ties. v0.4.2 tests the limit after
    // the first CIGAR, so --max_output 0 behaves like --max_output 1.
    per_cigar.sort_by_key(|_, counts| Reverse(counts.total));
    for (cigar, counts) in per_cigar.into_iter().take(args.max_output.max(1)) {
        if counts.total >= args.min_occur {
            print_counts(&String::from_utf8_lossy(&cigar), &counts);
        }
    }
    if !missing.is_empty() {
        eprintln!("Warning: this qscore model lacks required distributions for {}. \
                   Try more training data, a lower --min_occur or a higher --max_output.",
                  missing.join(", "));
    }
}


#[derive(Default)]
struct QScoreCounts {
    total: usize,
    counts: Vec<usize>,
}

impl QScoreCounts {
    fn add(&mut self, score: usize) {
        if self.counts.len() <= score {
            self.counts.resize(score + 1, 0);
        }
        self.counts[score] += 1;
        self.total += 1;
    }

    fn model_line(&self, name: &str) -> String {
        let mut line = format!("{name};{};", self.total);
        for (q, &count) in self.counts.iter().enumerate() {
            if count == 0 {
                continue;
            }
            // Python tests for an integer before rounding. Very small
            // nonzero fractions can therefore appear as "0." in a model.
            if count == self.total {
                write!(line, "{q}:1,").unwrap();
            } else {
                let fraction = format!("{:.6}", count as f64 / self.total as f64);
                write!(line, "{q}:{},", fraction.trim_end_matches('0')).unwrap();
            }
        }
        line
    }
}


/// Count each base's qscore both overall and for each CIGAR window centred on that base.
fn count_qscores(alignment: &AlignedSequences, max_k: usize, max_del: usize,
                 overall: &mut QScoreCounts, per_cigar: &mut IndexMap<Vec<u8>, QScoreCounts>) {
    // A window starts and ends on read bases, so each deletion run is
    // either entirely inside or entirely outside it. Collapse runs once.
    let mut cigar = Vec::with_capacity(alignment.read.len());
    let mut positions = Vec::new();
    let mut deletion_length = 0;
    for (i, &base) in alignment.read.iter().enumerate() {
        if base == b' ' {
            deletion_length += 1;
            if deletion_length <= max_del {
                cigar.push(b'D');
            }
            continue;
        }
        deletion_length = 0;
        let quality = alignment.qualities[i];
        if !(33..=126).contains(&quality) {
            quit_with_error("invalid FASTQ quality character");
        }
        let score = (quality - 33) as usize;
        overall.add(score);
        positions.push((cigar.len(), score));
        cigar.push(match alignment.reference[i] {
            b' ' => b'I',
            reference if reference == base => b'=',
            _ => b'X',
        });
    }

    // Visit odd window sizes in increasing order for each alignment.
    for k in (1..=max_k.min(positions.len())).step_by(2) {
        for window in positions.windows(k) {
            let context = &cigar[window[0].0..=window[k - 1].0];
            let score = window[k / 2].1;
            model_entry(per_cigar, context).add(score);
        }
    }
}


/// Align the entire padded read. Bases removed by trimming still get quality scores and
/// contribute to the identity printed in the FASTQ header.
pub fn get_qscores(seq: &[u8], fragment: &[u8], model: &QScoreModel,
                   rng: &mut impl Rng) -> (Vec<u8>, f64) {
    let cigar = align(seq, fragment);
    let identity = identity_from_cigar(&cigar);
    let mut positions = Vec::with_capacity(seq.len());
    positions.extend(cigar.iter().enumerate().filter_map(|(i, &op)| (op != b'D').then_some(i)));
    debug_assert_eq!(positions.len(), seq.len());
    let margin = (model.kmer_size - 1) / 2;
    let mut qualities = Vec::with_capacity(seq.len());
    for i in 0..seq.len() {
        // Shrink both sides equally near the ends. Include any intervening
        // deletions when extracting the alignment context for this base.
        let radius = margin.min(i).min(seq.len() - i - 1);
        let context = &cigar[positions[i - radius]..=positions[i + radius]];
        qualities.push(model.get_qscore(context, rng));
    }
    (qualities, identity)
}


pub struct QScoreModel {
    pub kmer_size: usize,
    distributions: HashMap<Vec<u8>, Distribution>,
}


struct Distribution {
    scores: Vec<u8>,
    weights: WeightedIndex<f64>,
}

impl Distribution {
    fn uniform((low, high): (u8, u8)) -> Self {
        let scores: Vec<_> = (low..=high).collect();
        let weights = WeightedIndex::new(std::iter::repeat_n(1.0, scores.len())).unwrap();
        Self { scores, weights }
    }
}


impl QScoreModel {
    pub fn new(name: &str) -> Self {
        let mut model = Self { kmer_size: 1, distributions: HashMap::new() };
        match name {
            "random" => {
                eprintln!("\nUsing a random qscore model");
                for op in b"=XI" {
                    model.distributions.insert(vec![*op], Distribution::uniform(RANDOM_QSCORES));
                }
            }
            "ideal" => {
                eprintln!("\nUsing an ideal qscore model");
                model.kmer_size = 9;
                for op in b"XI" {
                    model.distributions.insert(vec![*op], Distribution::uniform(IDEAL_QSCORES[0]));
                }
                for (i, &range) in IDEAL_QSCORES[1..].iter().enumerate() {
                    model.distributions.insert(vec![b'='; 2 * i + 1], Distribution::uniform(range));
                }
            }
            _ => model.load_from_file(name),
        }
        model
    }

    fn load_from_file(&mut self, name: &str) {
        let invalid = || {
            quit_with_error(&format!("{name} does not seem to be a valid qscore model file"))
        };
        for line in ModelKind::Qscore.lines(name) {
            let mut fields = line.trim().split(';');
            let cigar = fields.next().unwrap();
            if cigar == "overall" {
                continue;
            }
            let Some(pairs) = fields.nth(1) else { invalid() };
            let k = cigar.bytes().filter(|&b| b != b'D').count();
            if k.is_multiple_of(2) {
                invalid();
            }
            self.kmer_size = self.kmer_size.max(k);

            let mut scores = Vec::new();
            let mut probs = Vec::new();
            for field in pairs.split(',').filter(|s| !s.is_empty()) {
                let Some((score, prob)) = field.split_once(':') else { invalid() };
                let Some(q) = score.parse::<u8>().ok().filter(|&q| q <= 93) else { invalid() };
                let prob = prob.parse::<f64>().ok();
                let Some(prob) = prob.filter(|x| x.is_finite() && *x >= 0.0) else { invalid() };
                scores.push(q);
                probs.push(prob);
            }
            let weights = WeightedIndex::new(probs).unwrap_or_else(|_| invalid());
            self.distributions.insert(cigar.as_bytes().to_vec(), Distribution { scores, weights });
        }
        for op in b"=XI" {
            if !self.distributions.contains_key(std::slice::from_ref(op)) {
                invalid();
            }
        }
        eprintln!("  done: loaded distributions for {} alignments", self.distributions.len());
    }

    /// Return the ASCII quality for the middle base. If a context is absent,
    /// trim one base from each end and discard newly exposed deletions.
    pub fn get_qscore(&self, mut cigar: &[u8], rng: &mut impl Rng) -> u8 {
        loop {
            if let Some(distribution) = self.distributions.get(cigar) {
                return distribution.scores[rng.sample(&distribution.weights)] + 33;
            }
            cigar = &cigar[1..cigar.len() - 1];
            while cigar.first() == Some(&b'D') {
                cigar = &cigar[1..];
            }
            while cigar.last() == Some(&b'D') {
                cigar = &cigar[..cigar.len() - 1];
            }
        }
    }
}


#[cfg(test)]
mod tests {
    use sha2::{Digest, Sha256};

    use super::*;
    use crate::random::rng_for_stream;

    #[test]
    fn test_training_uses_middle_read_quality_and_caps_deletions() {
        let alignment = AlignedSequences {
            reference: b"ACCGT AC".to_vec(),
            read: b"A   TGTG".to_vec(),
            qualities: b"!   +5?I".to_vec(),
        };
        for (max_del, expected) in [(0, "==I"), (1, "=D=I"), (2, "=DD=I"), (6, "=DDD=I")] {
            let mut overall = QScoreCounts::default();
            let mut counts = IndexMap::new();
            count_qscores(&alignment, 3, max_del, &mut overall, &mut counts);
            assert_eq!(overall.model_line("overall"),
                       "overall;5;0:0.2,10:0.2,20:0.2,30:0.2,40:0.2,");
            let contexts: Vec<_> = counts.keys().map(|k| std::str::from_utf8(k).unwrap()).collect();
            assert_eq!(contexts, ["=", "I", "X", expected, "=IX", "IXX"]);
            assert_eq!(counts[expected.as_bytes()].model_line(expected),
                       format!("{expected};1;10:1,"));
            assert_eq!(counts[b"=IX".as_slice()].model_line("=IX"), "=IX;1;20:1,");
        }
    }

    #[test]
    fn test_qscore_fraction_formatting() {
        let mut counts = QScoreCounts::default();
        for score in [4, 1, 4] {
            counts.add(score);
        }
        assert_eq!(counts.model_line("X"), "X;3;1:0.333333,4:0.666667,");
        let rare = QScoreCounts { total: 3_000_000, counts: vec![1, 2_999_999] };
        assert_eq!(rare.model_line("I"), "I;3000000;0:0.,1:1.,");
    }

    #[test]
    fn test_quality_context_spans_deletions() {
        let model = QScoreModel::new("ideal");
        let mut rng = rng_for_stream(47, 0);
        let (qualities, identity) = get_qscores(b"ACGATACT", b"ACGTTGATCT", &model, &mut rng);
        assert_eq!(identity, 0.7);
        assert_eq!(qualities, b"&+&#&'&(");
    }

    #[test]
    fn test_deletions_at_read_ends() {
        // Both alignments caused crashes in earlier versions of get_qscores.
        let model = QScoreModel::new("nanopore2018");
        let mut rng = rng_for_stream(42, 0);
        let seq = b"CGGGCGCAACGCGTTCGATGCTCCACGTCAGTGAGCCTAAGCATATAAGCGAAAGGCT";
        let frag = b"CGTCCGCTACGGCGGCAGTTCCCCATTCTTCCCCCGCATCGAGTGATAAACCGTAAACATGGGCGTAGACGGCATCCCCT";
        assert!(align(seq, frag).ends_with(b"D"));
        assert_eq!(get_qscores(seq, frag, &model, &mut rng).0.len(), seq.len());

        let seq = b"CGGCGGCAGTTCCCCATTCTTCCCCCGCATCGAGTGATAAACCGTAAACATGGGCGTAGACGGCATCCCCT";
        let frag = b"ATATCGGCGGCAGTTCCCCATTCTTCCCCCGCATCGAGTGATAAACCGTAAACATGGGCGTAGACGGCATCCCCT";
        assert!(align(seq, frag).starts_with(b"D"));
        assert_eq!(get_qscores(seq, frag, &model, &mut rng).0.len(), seq.len());
    }

    #[test]
    #[should_panic(expected = "are you sure your reference file and alignment file match?")]
    fn test_mismatched_reference_names() {
        let inputs = crate::ModelInputs {
            reference: "tests/data/test_alignment_ref_bad_names.fasta".into(),
            reads: "tests/data/test_alignment_reads.fastq".into(),
            alignment: "tests/data/test_alignment.paf".into(),
            max_alignments: None,
        };
        qscore_model(QScoreModelArgs { inputs, k_size: 3, max_del: 6, min_occur: 1, max_output: 10 });
    }

    #[test]
    fn test_seeded_qscores() {
        for row in include_str!("../tests/data/seeded_models.tsv").lines() {
            let fields: Vec<_> = row.split('\t').collect();
            let name = if fields[0] == "custom" { "tests/data/simple_qscore_model" } else { fields[0] };
            let model = QScoreModel::new(name);
            let mut cigars: Vec<_> = model.distributions.keys().collect();
            assert_eq!(cigars.len(), fields[2].parse::<usize>().unwrap());
            cigars.sort_unstable();
            let mut rng = rng_for_stream(42, 0);
            let mut hash = Sha256::new();
            for cigar in cigars {
                for _ in 0..3 {
                    hash.update([model.get_qscore(cigar, &mut rng)]);
                }
            }
            assert_eq!(format!("{:x}", hash.finalize()), fields[4], "{name}");
        }
    }

    #[test]
    fn test_ideal_fallback() {
        let model = QScoreModel::new("ideal");
        let mut rng = rng_for_stream(42, 0);
        assert_eq!(model.kmer_size, 9);
        assert!((1..=3).contains(&(model.get_qscore(b"=DDXDD=", &mut rng) - 33)));
        assert!((41..=50).contains(&(model.get_qscore(b"=========", &mut rng) - 33)));
    }

    #[test]
    fn test_trained_model() {
        let model = QScoreModel::new("tests/data/qscore_model");
        assert_eq!(model.kmer_size, 3);
        assert_eq!(model.distributions.len(), 12);
        assert_eq!(model.get_qscore(b"X", &mut rng_for_stream(7, 0)), 33 + 17);
    }

    #[test]
    #[should_panic(expected = "valid qscore model")]
    fn test_malformed_file() {
        QScoreModel::new("tests/data/simple_qscore_model_bad_format");
    }
}
