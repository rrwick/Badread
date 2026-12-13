// The error_model command and the k-mer distributions used by simulate.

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

use crate::ErrorModelArgs;
use crate::alignment::{AlignedSequences, align, training_alignments};
use crate::misc::{ModelKind, get_random_base, model_entry, only_acgt, quit_with_error};


const MIN_KMER_SIZE: usize = 3;


pub fn error_model(args: ErrorModelArgs) {
    if args.k_size < MIN_KMER_SIZE {
        quit_with_error(&format!("error model k-mer size must be at least {MIN_KMER_SIZE}"));
    }
    let mut counts = KmerCounts::new();
    for alignment in training_alignments(&args.inputs, b'-') {
        count_kmers(&alignment, args.k_size, &mut counts);
    }
    eprintln!();

    // v0.4.2 iterates over the product of ACGT and skips unobserved k-mers.
    counts.sort_unstable_keys();
    let mut stdout = io::stdout().lock();
    for (kmer, alternatives) in counts {
        let line = error_model_line(&kmer, alternatives, args.max_alt);
        writeln!(stdout, "{line}")
            .unwrap_or_else(|e| quit_with_error(&format!("could not write error model: {e}")));
    }
}


type Alternatives = IndexMap<Vec<u8>, usize>;
type KmerCounts = IndexMap<Vec<u8>, Alternatives>;


/// Count the read sequences aligned to each reference k-mer. Both ends must match.
fn count_kmers(alignment: &AlignedSequences, k: usize, counts: &mut KmerCounts) {
    // Map each reference base to the read offsets immediately before and
    // after its column. This keeps internal insertions inside a window and
    // excludes insertions just outside either end.
    let mut reference = Vec::new();
    let mut read = Vec::new();
    let mut starts = Vec::new();
    let mut ends = Vec::new();
    for (&ref_base, &read_base) in alignment.reference.iter().zip(&alignment.read) {
        let start = read.len();
        if read_base != b'-' {
            read.push(read_base);
        }
        if ref_base != b'-' {
            reference.push(ref_base);
            starts.push(start);
            ends.push(read.len());
        }
    }

    for (i, kmer) in reference.windows(k).enumerate() {
        let alt = &read[starts[i]..ends[i + k - 1]];
        if alt.len() > 1 && kmer[0] == alt[0] && kmer.last() == alt.last() &&
                only_acgt(kmer) && only_acgt(alt) {
            let alternatives = model_entry(counts, kmer);
            *model_entry(alternatives, alt) += 1;
        }
    }
}


fn error_model_line(kmer: &[u8], mut alternatives: Alternatives, max_alt: usize) -> String {
    let total = alternatives.values().sum::<usize>() as f64;

    // The unchanged k-mer always comes first, even when its count is zero.
    let unchanged = alternatives.shift_remove(kmer).unwrap_or(0);
    let mut line = format!("{},{:.6};", String::from_utf8_lossy(kmer), unchanged as f64 / total);

    // Stable sorting preserves observation order when a tie spans max_alt.
    alternatives.sort_by_key(|_, &count| Reverse(count));
    for (alt, count) in alternatives.into_iter().take(max_alt) {
        write!(line, "{},{:.6};", String::from_utf8_lossy(&alt), count as f64 / total).unwrap();
    }
    line
}


pub struct ErrorModel {
    pub kmer_size: usize,
    distributions: HashMap<Vec<u8>, Distribution>,
}


struct Distribution {
    alternatives: Vec<AlignedKmer>,
    weights: WeightedIndex<f64>,
}


// Python stores a string per position. Consecutive offsets let us return
// the same slices without a separate allocation for each base.
pub struct AlignedKmer {
    pub sequence: Vec<u8>,
    offsets: Vec<usize>,
}

impl AlignedKmer {
    pub fn base(&self, i: usize) -> &[u8] {
        &self.sequence[self.offsets[i]..self.offsets[i + 1]]
    }
}


impl ErrorModel {
    pub fn new(name: &str) -> Self {
        let mut distributions = HashMap::new();
        if name == "random" {
            eprintln!("\nUsing a random error model");
            return Self { kmer_size: 1, distributions };
        }

        let invalid = || {
            quit_with_error(&format!("{name} does not seem to be a valid error model file"))
        };
        let mut kmer_size = 0;
        for line in ModelKind::Error.lines(name) {
            let Some((kmer, _)) = line.split_once(',') else { invalid() };
            let kmer = kmer.as_bytes();
            if kmer_size == 0 {
                kmer_size = kmer.len();
            }
            if kmer.len() != kmer_size || kmer_size < MIN_KMER_SIZE {
                invalid();
            }
            let mut alternatives = Vec::new();
            let mut probs = Vec::new();
            for field in line.trim().split(';').filter(|s| !s.is_empty()) {
                let Some((alt, probability)) = field.split_once(',') else { invalid() };
                let alt = alt.as_bytes();
                if alternatives.is_empty() && alt != kmer {
                    invalid();
                }
                if alt.len() < 2 || kmer.first() != alt.first() || kmer.last() != alt.last() {
                    invalid();
                }
                let prob = probability.trim().parse::<f64>().ok();
                let Some(prob) = prob.filter(|x| x.is_finite() && *x >= 0.0) else { invalid() };
                alternatives.push(align_kmers(kmer, alt));
                probs.push(prob);
            }

            // The probability missing after truncation belongs to a random change.
            let remainder = 1.0 - probs.iter().sum::<f64>();
            if remainder > 0.0 {
                probs.push(remainder);
            }
            let weights = WeightedIndex::new(probs).unwrap_or_else(|_| invalid());
            distributions.insert(kmer.to_vec(), Distribution { alternatives, weights });
        }
        if distributions.is_empty() {
            invalid();
        }
        eprintln!("  done: loaded distributions for {} {kmer_size}-mers", distributions.len());
        Self { kmer_size, distributions }
    }

    /// None calls for a single random change, including unknown k-mers.
    pub fn choose(&self, kmer: &[u8], rng: &mut impl Rng) -> Option<&AlignedKmer> {
        let distribution = self.distributions.get(kmer)?;
        distribution.alternatives.get(rng.sample(&distribution.weights))
    }
}


pub fn add_one_random_change(kmer: &[u8], rng: &mut impl Rng) -> AlignedKmer {
    let error_type = rng.random_range(0..3);
    let pos = rng.random_range(0..kmer.len());
    let mut sequence = kmer.to_vec();
    let mut offsets: Vec<_> = (0..=kmer.len()).collect();
    match error_type {
        0 => {
            while sequence[pos] == kmer[pos] {
                sequence[pos] = get_random_base(rng);
            }
        }
        1 => {
            let after = rng.random::<bool>();
            sequence.insert(pos + usize::from(after), get_random_base(rng));
            for offset in &mut offsets[pos + 1..] {
                *offset += 1;
            }
        }
        _ => {
            sequence.remove(pos);
            for offset in &mut offsets[pos + 1..] {
                *offset -= 1;
            }
        }
    }
    AlignedKmer { sequence, offsets }
}


fn align_kmers(kmer: &[u8], alt: &[u8]) -> AlignedKmer {
    let mut offsets = Vec::with_capacity(kmer.len() + 1);
    offsets.extend([0, 1]);
    // The outer bases are fixed. Insertions belong to the preceding base.
    for op in align(&alt[1..alt.len() - 1], &kmer[1..kmer.len() - 1]) {
        let end = *offsets.last().unwrap();
        match op {
            b'I' => *offsets.last_mut().unwrap() += 1,
            b'D' => offsets.push(end),
            _    => offsets.push(end + 1),
        }
    }
    offsets.push(alt.len());
    // v0.4.2 moves a single insertion off the first base onto the second.
    if offsets[1] == 2 {
        offsets[1] = 1;
    }
    AlignedKmer { sequence: alt.to_vec(), offsets }
}


#[cfg(test)]
mod tests {
    use sha2::{Digest, Sha256};

    use super::*;
    use crate::random::rng_for_stream;

    #[test]
    fn test_kmer_windows_span_indels() {
        let alignment = AlignedSequences {
            reference: b"AC-GTAC".to_vec(),
            read: b"ACTG-AC".to_vec(),
            qualities: vec![],
        };
        let mut counts = KmerCounts::new();
        count_kmers(&alignment, 3, &mut counts);
        // A deletion inside GTA is valid. Windows ending or starting on
        // the deleted T fail the requirement for matching outer bases.
        assert_eq!(counts.len(), 2);
        assert_eq!(counts[b"ACG".as_slice()][b"ACTG".as_slice()], 1);
        assert_eq!(counts[b"GTA".as_slice()][b"GA".as_slice()], 1);
        let mut pairs = KmerCounts::new();
        count_kmers(&alignment, 2, &mut pairs);
        assert_eq!(pairs[b"CG".as_slice()][b"CTG".as_slice()], 1);
        assert_eq!(pairs[b"AC".as_slice()][b"AC".as_slice()], 2);
    }

    #[test]
    fn test_skip_ambiguous_and_mismatched_ends() {
        let mut counts = KmerCounts::new();
        for (reference, read) in [(b"ANG", b"ACG"), (b"ACG", b"ANG"),
                                  (b"ACG", b"ATC"), (b"ACG", b"TCG")] {
            let alignment = AlignedSequences {
                reference: reference.to_vec(),
                read: read.to_vec(),
                qualities: vec![],
            };
            count_kmers(&alignment, 3, &mut counts);
        }
        assert!(counts.is_empty());
    }

    #[test]
    fn test_alternatives_keep_first_seen_order_and_original_total() {
        let mut alts = Alternatives::new();
        for alt in [b"ATG", b"ACG", b"AAG", b"AGG", b"AGG"] {
            *model_entry(&mut alts, alt) += 1;
        }
        assert_eq!(error_model_line(b"ACG", alts.clone(), 2),
                   "ACG,0.200000;AGG,0.400000;ATG,0.200000;");
        assert_eq!(error_model_line(b"ACG", alts, 0), "ACG,0.200000;");
        let missing = Alternatives::from([(b"AG".to_vec(), 3)]);
        assert_eq!(error_model_line(b"ACG", missing, 1), "ACG,0.000000;AG,1.000000;");
    }

    #[test]
    fn test_random_changes() {
        let mut rng = rng_for_stream(27, 0);
        let mut counts = [0; 3];
        for _ in 0..3000 {
            let alt = add_one_random_change(b"ACGT", &mut rng);
            let changed = (0..4).filter(|&i| alt.base(i) != &b"ACGT"[i..i + 1]);
            assert_eq!(changed.count(), 1);
            counts[alt.sequence.len() - 3] += 1;
        }
        // Deletions, substitutions and insertions are equally likely.
        assert!(counts.iter().all(|&n| (850..1150).contains(&n)));
    }

    #[test]
    fn test_seeded_alternatives() {
        for row in include_str!("../tests/data/seeded_models.tsv").lines() {
            let fields: Vec<_> = row.split('\t').collect();
            let name = if fields[0] == "custom" { "tests/data/4-mer_error_model" } else { fields[0] };
            let model = ErrorModel::new(name);
            let mut kmers: Vec<_> = model.distributions.keys().collect();
            assert_eq!(kmers.len(), fields[1].parse::<usize>().unwrap());
            kmers.sort_unstable();
            let mut rng = rng_for_stream(42, 0);
            let mut hash = Sha256::new();
            for kmer in kmers {
                for _ in 0..3 {
                    if let Some(alt) = model.choose(kmer, &mut rng) {
                        for i in 0..model.kmer_size {
                            if i != 0 {
                                hash.update(b"|");
                            }
                            hash.update(alt.base(i));
                        }
                    } else {
                        hash.update(b"?");
                    }
                    hash.update(b"\n");
                }
            }
            assert_eq!(format!("{:x}", hash.finalize()), fields[3], "{name}");
        }
    }

    #[test]
    fn test_aligned_alternatives() {
        for (alt, pieces) in [
            ("ACT", ["A", "C", "", "T"]),
            ("ATCGT", ["A", "TC", "G", "T"]),
            ("ACGTT", ["A", "C", "GT", "T"]),
            ("AT", ["A", "", "", "T"]),
        ] {
            let aligned = align_kmers(b"ACGT", alt.as_bytes());
            assert_eq!(aligned.sequence, alt.as_bytes());
            for (i, part) in pieces.iter().enumerate() {
                assert_eq!(aligned.base(i), part.as_bytes());
            }
        }
    }

    #[test]
    #[should_panic(expected = "error model k-mer size must be at least 3")]
    fn test_kmer_size_too_small() {
        use clap::Parser;
        use crate::Cli;

        let args = ["badread", "error_model", "-r", "ref.fa", "-R", "reads.fq", "-a", "reads.paf",
                    "--k_size", "2"];
        let Cli::ErrorModel(args) = Cli::try_parse_from(args).unwrap() else { panic!() };
        error_model(args);
    }

    #[test]
    #[should_panic(expected = "are you sure your read file and alignment file match?")]
    fn test_mismatched_read_names() {
        let inputs = crate::ModelInputs {
            reference: "tests/data/test_alignment_ref.fasta".into(),
            reads: "tests/data/test_alignment_reads_bad_names.fastq".into(),
            alignment: "tests/data/test_alignment.paf".into(),
            max_alignments: None,
        };
        error_model(ErrorModelArgs { inputs, k_size: 4, max_alt: 25 });
    }

    #[test]
    fn test_trained_and_random_models() {
        let trained = ErrorModel::new("tests/data/error_model");
        assert_eq!(trained.kmer_size, 4);
        assert_eq!(trained.distributions.len(), 256);
        let mut rng = rng_for_stream(42, 0);
        assert_eq!(trained.choose(b"AAAA", &mut rng).unwrap().sequence, b"AAAA");
        assert!(trained.choose(b"NAAA", &mut rng).is_none());
        assert!(ErrorModel::new("random").choose(b"A", &mut rng).is_none());
    }
}
