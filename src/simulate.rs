// The simulate command, from fragment selection to FASTQ output.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use rand::{Rng, RngExt};
use rand::distr::weighted::WeightedIndex;
use rand_distr::{Beta, Geometric};
use std::borrow::Cow;
use std::io::{self, Write};
use std::path::Path;
use std::sync::{Mutex, mpsc};
use std::thread;

use crate::SimulateArgs;
use crate::alignment::{align, identity_from_cigar};
use crate::error_model::{ErrorModel, add_one_random_change};
use crate::fragment_lengths::FragmentLengths;
use crate::identities::Identities;
use crate::misc::{ModelKind, Reference, float_to_str, get_random_sequence, load_fasta, only_acgt,
                  parameters, quit_with_error, reverse_complement, with_commas};
use crate::qscore_model::{QScoreModel, get_qscores};
use crate::random::{random_seed, rng_for_stream};
use crate::settings::{ALIGNMENT_INTERVAL, ALIGNMENT_SIZE, CHIMERA_END_ADAPTER_CHANCE,
                      CHIMERA_START_ADAPTER_CHANCE};


pub fn simulate(args: SimulateArgs) {
    check_settings(&args);
    let lengths = FragmentLengths::new(&args.length);
    let identities = Identities::new(&args.identity);
    let glitches = parameters(&args.glitches, "glitches");
    if glitches.iter().any(|&x| x < 0.0) {
        quit_with_error("--glitches must contain non-negative values");
    }
    let mut start = Adapter::new(&args.start_adapter, &args.start_adapter_seq, "start");
    let mut end = Adapter::new(&args.end_adapter, &args.end_adapter_seq, "end");

    eprintln!("\nBadread v{}\nlong read simulation", env!("CARGO_PKG_VERSION"));
    let seed = args.seed.unwrap_or_else(random_seed);
    eprintln!("Random seed: {seed}");
    let mut rng = rng_for_stream(seed, 0);

    let (mut refs, ref_size) = load_reference(&args.reference);
    let target = get_target_size(ref_size, &args.quantity);
    if target == 0 {
        quit_with_error("target read set size is zero");
    }

    // Keep the reverse strands and sampling weights in the same order as the FASTA records.
    let reverse_refs: Vec<_> = refs.values().map(|c| reverse_complement(&c.sequence)).collect();

    lengths.print_summary();
    adjust_depths(&mut refs, &lengths, args.small_plasmid_bias, &mut rng);
    identities.print_summary();
    let error_model = ErrorModel::new(&args.error_model);
    let qscore_model = QScoreModel::new(&args.qscore_model);
    let contig_weights = get_ref_contig_weights(&refs);

    print_glitch_summary(glitches);
    start.build_sequence(&mut rng);
    end.build_sequence(&mut rng);
    start.print_summary("Start");
    end.print_summary("End");

    eprintln!("\nOther problems:");
    eprintln!("  chimera join rate: {}%", args.chimeras);
    eprintln!("  junk read rate:    {}%", args.junk_reads);
    eprintln!("  random read rate:  {}%", args.random_reads);

    eprintln!("\nTarget read set size: {} bp\n", with_commas(target));

    let fragments = FragmentGenerator {
        refs,
        reverse_refs,
        contig_weights,
        lengths,
        start,
        end,
        junk_rate: args.junk_reads / 100.0,
        random_rate: args.random_reads / 100.0,
        chimera_rate: args.chimeras / 100.0,
        glitches,
    };

    let generate = |attempt| -> Result<Option<FastqRecord>, &'static str> {
        let mut rng = rng_for_stream(seed, attempt);
        let (fragment, info) = fragments.build_fragment(&mut rng)?;
        let target_identity = identities.get_identity(&mut rng);
        let read = sequence_fragment(&fragment, target_identity, &error_model, &qscore_model,
                                     &mut rng);
        // Empty reads consume an attempt, but only non-empty reads draw a name.
        if read.sequence.is_empty() {
            return Ok(None);
        }
        Ok(Some(FastqRecord { read, id: rng.random(), info, fragment_len: fragment.len() }))
    };

    let mut stdout = io::stdout().lock();
    let (mut count, mut total) = (0, 0);
    let mut last_percent = 0.0;
    eprint!("{}", progress_message(count, total, last_percent));
    run_attempts(usize::from(args.threads.get()), generate, |result| {
        let Some(record) = result.unwrap_or_else(|message| quit_with_error(message)) else {
            return false;
        };
        record.write_fastq(&mut stdout);
        total += record.read.sequence.len();
        count += 1;
        let percent = progress_percent(total, target);
        if percent > last_percent {
            eprint!("{}", progress_message(count, total, percent));
            last_percent = percent;
        }
        total >= target
    });
    eprintln!("\n");
}


/// Consume attempts in stream order until the writer reaches its target.
fn run_attempts<T: Send>(threads: usize, generate: impl Fn(u64) -> T + Sync,
                         mut write: impl FnMut(T) -> bool) {
    if threads == 1 {
        for attempt in 1.. {
            if write(generate(attempt)) {
                return;
            }
        }
    }

    // Reserve a place in the output queue while assigning the stream number. The writer
    // holds one more attempt outside the queue while it waits for that read to finish.
    let (queue, pending) = mpsc::sync_channel(4 * threads - 1);
    let last_attempt = Mutex::new(0);
    let worker = || loop {
        let (reply, result) = mpsc::sync_channel(1);
        let attempt = {
            let mut last = last_attempt.lock().unwrap();
            if queue.send(result).is_err() {
                break;
            }
            *last += 1;
            *last
        };
        if reply.send(generate(attempt)).is_err() {
            break;
        }
    };

    thread::scope(|scope| {
        for _ in 0..threads {
            thread::Builder::new().spawn_scoped(scope, worker).unwrap_or_else(|e| {
                quit_with_error(&format!("could not start simulation thread: {e}"))
            });
        }
        for result in pending {
            if write(result.recv().unwrap()) {
                break;
            }
        }
    });
}


fn read_name(bits: u128) -> String {
    // Format all 128 random bits without setting UUID version bits.
    let hex = format!("{bits:032x}");
    format!("{}-{}-{}-{}-{}", &hex[..8], &hex[8..12], &hex[12..16], &hex[16..20], &hex[20..])
}


struct FragmentGenerator {
    refs: Reference,
    reverse_refs: Vec<Vec<u8>>,
    contig_weights: WeightedIndex<f64>,
    lengths: FragmentLengths,
    start: Adapter,
    end: Adapter,
    junk_rate: f64,
    random_rate: f64,
    chimera_rate: f64,
    glitches: [f64; 3],
}

impl FragmentGenerator {
    fn build_fragment(&self, rng: &mut impl Rng) -> Result<(Vec<u8>, String), &'static str> {
        let start_len = self.start.fragment_length(rng);
        let mut fragment = self.start.sequence[self.start.sequence.len() - start_len..].to_vec();
        let (seq, mut info) = self.get_fragment(rng)?;
        fragment.extend_from_slice(&seq);

        while rng.random::<f64>() < self.chimera_rate {
            // Chimera junctions use complete adapters, independently of the
            // rates and amounts used for the two ends of the read.
            if rng.random::<f64>() < CHIMERA_END_ADAPTER_CHANCE {
                fragment.extend_from_slice(&self.end.sequence);
            }
            if rng.random::<f64>() < CHIMERA_START_ADAPTER_CHANCE {
                fragment.extend_from_slice(&self.start.sequence);
            }
            let (seq, next_info) = self.get_fragment(rng)?;
            fragment.extend_from_slice(&seq);
            info.push_str(" chimera ");
            info.push_str(&next_info);
        }
        let end_len = self.end.fragment_length(rng);
        fragment.extend_from_slice(&self.end.sequence[..end_len]);
        Ok((add_glitches(fragment, self.glitches, rng), info))
    }

    fn get_fragment(&self, rng: &mut impl Rng) -> Result<(Vec<u8>, String), &'static str> {
        let length = self.lengths.get_fragment_length(rng);
        let draw = rng.random::<f64>();
        if draw < self.junk_rate {
            let repeat_len = rng.random_range(1..=5);
            let repeat = get_random_sequence(repeat_len, rng);
            let seq = repeat.into_iter().cycle().take(length).collect();
            return Ok((seq, "junk_seq".to_owned()));
        }
        if draw < self.junk_rate + self.random_rate {
            return Ok((get_random_sequence(length, rng), "random_seq".to_owned()));
        }

        // Retry the contig and strand, keeping the original fragment length.
        for _ in 0..1000 {
            if let Some(fragment) = self.get_real_fragment(length, rng) {
                return Ok(fragment);
            }
        }
        Err("failed to generate any sequence fragments - \
             are your read lengths incompatible with your reference contig lengths?")
    }

    fn get_real_fragment(&self, length: usize, rng: &mut impl Rng) -> Option<(Vec<u8>, String)> {
        let index = if self.refs.len() == 1 {
            0
        } else {
            rng.sample(&self.contig_weights)
        };
        let (name, contig) = self.refs.get_index(index).unwrap();
        let forward = &contig.sequence;
        let reverse = &self.reverse_refs[index];
        let positive = rng.random();
        let (seq, opposite, hairpin) = if positive {
            (forward, reverse, contig.hairpin_right)
        } else {
            (reverse, forward, contig.hairpin_left)
        };

        let n = seq.len();
        if length > n && contig.circular {
            return None;
        }
        let segment = |positive: bool, start: usize, end: usize| {
            if positive {
                format!("{name},+strand,{start}-{end}")
            } else {
                format!("{name},-strand,{}-{}", n - end, n - start)
            }
        };
        if length >= n && !contig.circular && !hairpin {
            return Some((seq.clone(), segment(positive, 0, n)));
        }

        let start = rng.random_range(0..n);
        let end = start + length.min(n - start);
        let mut fragment = seq[start..end].to_vec();
        let mut info = segment(positive, start, end);
        let remaining = length - fragment.len();
        if remaining > 0 && contig.circular {
            fragment.extend_from_slice(&seq[..remaining]);
            info.push_str(" circular ");
            info.push_str(&segment(positive, 0, remaining));
        } else if remaining > 0 && hairpin {
            let extra = remaining.min(n - start);
            fragment.extend_from_slice(&opposite[..extra]);
            info.push_str(" hairpin ");
            info.push_str(&segment(!positive, 0, extra));
        }
        Some((fragment, info))
    }
}


fn glitch_length(mean: f64, rng: &mut impl Rng) -> usize {
    // Geometric counts failures before success. Badread counts the successful trial too.
    let failures = rng.sample(Geometric::new(1.0 / mean.max(1.0)).unwrap());
    usize::try_from(failures).unwrap_or(usize::MAX).saturating_add(1)
}


fn add_glitches(fragment: Vec<u8>, [rate, size, skip]: [f64; 3], rng: &mut impl Rng) -> Vec<u8> {
    if rate == 0.0 {
        return fragment;
    }
    let mut result = Vec::with_capacity(fragment.len());
    let mut i = 0;
    while i < fragment.len() {
        let distance = glitch_length(rate, rng);
        let end = i.saturating_add(distance).min(fragment.len());
        result.extend_from_slice(&fragment[i..end]);
        i = end;
        if i == fragment.len() {
            break;
        }
        if size > 0.0 {
            let length = glitch_length(size, rng);
            result.extend(get_random_sequence(length, rng));
        }
        if skip > 0.0 {
            i = i.saturating_add(glitch_length(skip, rng));
        }
    }
    result
}


struct SimulatedRead {
    sequence: Vec<u8>,
    qualities: Vec<u8>,
    identity: f64,
}


struct FastqRecord {
    read: SimulatedRead,
    id: u128,
    info: String,
    fragment_len: usize,
}

impl FastqRecord {
    fn write_fastq(&self, out: &mut impl Write) {
        let Self { read, id, info, fragment_len } = self;
        let name = read_name(*id);
        let header = format!("@{name} {info} length={} error-free_length={fragment_len} \
                              read_identity={:.3}%\n",
                             read.sequence.len(), read.identity * 100.0);
        for part in [header.as_bytes(), &read.sequence, b"\n+\n", &read.qualities, b"\n"] {
            out.write_all(part)
               .unwrap_or_else(|e| quit_with_error(&format!("could not write FASTQ: {e}")));
        }
    }
}


/// Add errors to the fragment until its estimated identity reaches the target, then assign
/// quality scores to the resulting read.
#[inline(always)]
fn sequence_fragment(fragment: &[u8], target_identity: f64, error_model: &ErrorModel,
                     qscore_model: &QScoreModel, rng: &mut impl Rng) -> SimulatedRead {
    // Buffer both ends so that the first and last bases can also receive errors.
    let k = error_model.kmer_size;
    let mut padded = get_random_sequence(k, rng);
    padded.reserve_exact(fragment.len() + k);
    padded.extend_from_slice(fragment);
    padded.extend(get_random_sequence(k, rng));
    let n = padded.len();

    // Each original position holds zero, one or several bases. Only allocate
    // new storage for positions that change, keeping indices fixed throughout.
    let mut bases: Vec<_> = padded.chunks(1).map(Cow::Borrowed).collect();
    let mut errors = 0.0;
    let mut changes = 0;
    let estimated_errors_needed = n as f64 * (1.0 - target_identity);
    for _ in 0..100 * n {
        if estimated_errors_needed < 0.5 || changes as f64 > 0.9 * n as f64 {
            break;
        }
        let estimated_identity = 1.0 - errors / n as f64;
        if estimated_identity <= target_identity {
            break;
        }

        // The final possible start is n - 1 - k, inclusive.
        let i = rng.random_range(0..n - k);
        let kmer = &padded[i..i + k];
        let random_change;
        let alternative = match error_model.choose(kmer, rng) {
            Some(alt) => alt,
            None => {
                random_change = add_one_random_change(kmer, rng);
                &random_change
            }
        };
        if alternative.sequence == kmer {
            continue;
        }
        for j in 0..k {
            let old = &kmer[j..j + 1];
            let new = alternative.base(j);
            if new == old || bases[i + j].as_ref() != old {
                continue;
            }
            bases[i + j] = Cow::Owned(new.to_vec());
            changes += 1;
            let new_errors = if new.len() < 2 { 1 } else { new.len() - 1 };
            errors += new_errors as f64 * estimated_identity.powf(1.5);

            // Recalibrate inside the k-mer loop, even halfway through an edit.
            if changes % ALIGNMENT_INTERVAL == 0 {
                errors = recalibrate_errors(&padded, &bases, errors, rng);
            }
        }
    }

    // Score the padded read before trimming. An edit can change the length of either end.
    let start_trim: usize = bases[..k].iter().map(|s| s.len()).sum();
    let end_trim: usize = bases[n - k..].iter().map(|s| s.len()).sum();
    let seq = bases.concat();
    drop(bases);
    let (qualities, identity) = get_qscores(&seq, &padded, qscore_model, rng);
    let end = seq.len() - end_trim;
    SimulatedRead {
        sequence: seq[start_trim..end].to_vec(),
        qualities: qualities[start_trim..end].to_vec(),
        identity,
    }
}


/// Use an alignment of the whole fragment or a randomly chosen section to update the error count.
fn recalibrate_errors(fragment: &[u8], bases: &[Cow<'_, [u8]>], errors: f64,
                      rng: &mut impl Rng) -> f64 {
    // The original sequence is the query here. Qscore generation reverses
    // these arguments, which can select a different path on tied alignments.
    let n = fragment.len();
    if n <= ALIGNMENT_SIZE {
        let cigar = align(fragment, &bases.concat());
        return (1.0 - identity_from_cigar(&cigar)) * n as f64;
    }
    let start = rng.random_range(0..=n - ALIGNMENT_SIZE);
    let end = start + ALIGNMENT_SIZE;
    let cigar = align(&fragment[start..end], &bases[start..end].concat());
    let estimate = (1.0 - identity_from_cigar(&cigar)) * n as f64;
    let weight = ALIGNMENT_SIZE as f64 / n as f64;
    estimate * weight + errors * (1.0 - weight)
}


fn check_settings(args: &SimulateArgs) {
    if !args.reference.is_file() {
        quit_with_error(&format!("{} is not a file", args.reference.display()));
    }
    ModelKind::Error.check(&args.error_model);
    ModelKind::Qscore.check(&args.qscore_model);
    if !(0.0..=50.0).contains(&args.chimeras) {
        quit_with_error("--chimeras must be between 0 and 50");
    }
    if !(0.0..=100.0).contains(&args.junk_reads) {
        quit_with_error("--junk_reads must be between 0 and 100");
    }
    if !(0.0..=100.0).contains(&args.random_reads) {
        quit_with_error("--random_reads must be between 0 and 100");
    }
    if args.junk_reads + args.random_reads > 100.0 {
        quit_with_error("--junk_reads and --random_reads cannot sum to more than 100");
    }
}


fn load_reference(path: &Path) -> (Reference, usize) {
    eprintln!("\nLoading reference from {}", path.display());
    let refs = load_fasta(path);
    let plural = if refs.len() == 1 { "" } else { "s" };
    eprintln!("  {} contig{plural}:", with_commas(refs.len()));
    let mut total = 0;
    let shown = if refs.len() > 100 { 10 } else { refs.len() };
    for (index, (name, contig)) in refs.iter().enumerate() {
        let len = contig.sequence.len();
        if len == 0 {
            quit_with_error(&format!("empty reference contig {name}"));
        }
        total += len;
        if index >= shown {
            continue;
        }
        let topology = if contig.circular { "circular" } else { "linear" };
        eprintln!("    {name}: {} bp, {topology}, {:.2}x depth", with_commas(len), contig.depth);
    }
    if refs.len() > shown {
        eprintln!("    ... {} contigs omitted", with_commas(refs.len() - shown));
    }
    if refs.len() > 1 {
        eprintln!("  total size: {} bp", with_commas(total));
    }
    (refs, total)
}


/// Compensate for fragments that are too long for their contig. Linear contigs can give
/// shorter fragments, while circular contigs reject these fragments altogether.
fn adjust_depths(refs: &mut Reference, lengths: &FragmentLengths, small_plasmid_bias: bool,
                 rng: &mut impl Rng) {
    if small_plasmid_bias && refs.values().all(|c| c.circular) {
        return;
    }
    let mut samples: Vec<_> = (0..100_000).map(|_| lengths.get_fragment_length(rng)).collect();
    samples.sort_unstable();
    let mut total = 0_u128;
    let mut prefix_sums = Vec::with_capacity(samples.len() + 1);
    prefix_sums.push(total);
    for &length in &samples {
        total += length as u128;
        prefix_sums.push(total);
    }

    for contig in refs.values_mut() {
        if contig.circular && small_plasmid_bias {
            continue;
        }
        let len = contig.sequence.len();
        let fits = samples.partition_point(|&length| length <= len);
        let mut passing = prefix_sums[fits];
        if !contig.circular {
            passing += (samples.len() - fits) as u128 * len as u128;
        }
        if passing == 0 {
            quit_with_error("fragment length distribution incompatible with reference lengths - \
                             try running with --small_plasmid_bias to avoid this error");
        }
        contig.depth *= total as f64 / passing as f64;
    }
}


fn get_ref_contig_weights(refs: &Reference) -> WeightedIndex<f64> {
    // Badread always selects a lone contig, even if its declared depth is zero.
    if refs.len() == 1 {
        return WeightedIndex::new([1.0]).unwrap();
    }
    let weights = refs.values().map(|c| c.depth * c.sequence.len() as f64);
    WeightedIndex::new(weights).unwrap_or_else(|_| {
        quit_with_error("total weighted reference length must be positive and finite")
    })
}


fn get_target_size(ref_size: usize, quantity: &str) -> usize {
    if let Ok(n) = quantity.trim().parse() {
        return n;
    }
    let invalid = || -> ! {
        quit_with_error("could not parse quantity\n--quantity must be either an absolute \
                         value (e.g. 250M) or a relative depth (e.g. 25x)")
    };
    let mut chars = quantity.chars();
    let factor = match chars.next_back() {
        Some('x' | 'X') => ref_size,
        Some('k' | 'K') => 1_000,
        Some('m' | 'M') => 1_000_000,
        Some('g' | 'G') => 1_000_000_000,
        _               => invalid(),
    };
    let value = chars.as_str().trim().parse::<f64>().ok();
    let Some(value) = value.filter(|v| v.is_finite() && *v >= 0.0) else { invalid() };
    (value * factor as f64).round_ties_even() as usize
}


struct Adapter {
    rate: f64,
    amount: f64,
    beta: Option<Beta<f64>>,
    sequence: Vec<u8>,
    random_length: Option<usize>,
}

impl Adapter {
    fn new(settings: &str, sequence: &str, which: &str) -> Self {
        let [rate, amount] = parameters(settings, &format!("{which}_adapter"));
        if !(0.0..=100.0).contains(&rate) {
            quit_with_error(&format!("--{which}_adapter rate must be between 0 and 100"));
        }
        if !(0.0..=100.0).contains(&amount) {
            quit_with_error(&format!("--{which}_adapter amount must be between 0 and 100"));
        }
        let random_length = sequence.parse().ok();
        let sequence = sequence.to_ascii_uppercase().into_bytes();
        if random_length.is_none() && !only_acgt(&sequence) {
            quit_with_error(&format!("--{which}_adapter_seq must be a DNA sequence or a number"));
        }
        let amount = amount / 100.0;
        let a = 2.0 * amount;
        let beta = (amount > 0.0 && amount < 1.0).then(|| Beta::new(a, 2.0 - a).unwrap());
        Self { rate: rate / 100.0, amount, beta, sequence, random_length }
    }

    fn build_sequence(&mut self, rng: &mut impl Rng) {
        if let Some(length) = self.random_length {
            self.sequence = get_random_sequence(length, rng);
        }
    }

    fn fragment_length(&self, rng: &mut impl Rng) -> usize {
        if self.sequence.is_empty() || self.rate == 0.0 || self.amount == 0.0 {
            return 0;
        }
        if rng.random::<f64>() >= self.rate {
            return 0;
        }
        match &self.beta {
            Some(beta) => (self.sequence.len() as f64 * rng.sample(beta)) as usize,
            None => self.sequence.len(),
        }
    }

    fn print_summary(&self, which: &str) {
        if self.sequence.is_empty() || self.rate <= 0.0 || self.amount <= 0.0 {
            eprintln!("\n{which} adapter: none");
            return;
        }
        let note = if self.random_length.is_some() { " (randomly generated)" } else { "" };
        eprintln!("\n{which} adapter:");
        eprintln!("  seq: {}{note}", String::from_utf8_lossy(&self.sequence));
        eprintln!("  rate:   {:.1}%", self.rate * 100.0);
        eprintln!("  amount: {:.1}%", self.amount * 100.0);
    }
}


fn print_glitch_summary([rate, size, skip]: [f64; 3]) {
    if rate == 0.0 {
        eprintln!("\nReads will have no glitches");
    } else {
        eprintln!("\nRead glitches:");
        eprintln!("  rate (mean distance between glitches) = {:>5}", float_to_str(rate));
        eprintln!("  size (mean length of random sequence) = {:>5}", float_to_str(size));
        eprintln!("  skip (mean sequence lost per glitch)  = {:>5}", float_to_str(skip));
    }
}


fn progress_percent(bp: usize, target: usize) -> f64 {
    let tenths = 1000 * bp.min(target) as u128 / target as u128;
    tenths as f64 / 10.0
}


// Keep the progress line the same width when switching from one read to two.
fn progress_message(count: usize, bp: usize, percent: f64) -> String {
    let plural = if count == 1 { " " } else { "s" };
    format!("\rSimulating: {} read{plural}  {} bp  {percent:.1}%", with_commas(count),
            with_commas(bp))
}


#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;
    use crate::Cli;

    fn fragment_generator() -> FragmentGenerator {
        let contig = crate::misc::Contig {
            sequence: b"GATTACAA".to_vec(),
            depth: 1.0,
            circular: false,
            hairpin_left: false,
            hairpin_right: false,
        };
        let reverse_refs = vec![reverse_complement(&contig.sequence)];
        let refs = Reference::from([("ref".to_string(), contig)]);
        FragmentGenerator {
            contig_weights: get_ref_contig_weights(&refs),
            refs,
            reverse_refs,
            lengths: FragmentLengths::new("200,0"),
            start: Adapter::new("100,100", "ACG", "start"),
            end: Adapter::new("100,100", "GCA", "end"),
            junk_rate: 0.0,
            random_rate: 0.0,
            chimera_rate: 0.0,
            glitches: [0.0; 3],
        }
    }

    #[test]
    fn test_linear_and_circular_fragments() {
        // Seed 49 picks the reverse strand and starts at position 6 of TTGTAATC.
        let mut generator = fragment_generator();
        let (seq, info) = generator.get_real_fragment(5, &mut rng_for_stream(49, 0)).unwrap();
        assert_eq!(seq, b"TC");
        assert_eq!(info, "ref,-strand,0-2");

        generator.refs[0].circular = true;
        let (seq, info) = generator.get_real_fragment(5, &mut rng_for_stream(49, 0)).unwrap();
        assert_eq!(seq, b"TCTTG");
        assert_eq!(info, "ref,-strand,0-2 circular ref,-strand,5-8");
        let (seq, info) = generator.get_real_fragment(8, &mut rng_for_stream(27, 0)).unwrap();
        assert_eq!(seq, b"ATTACAAG");
        assert_eq!(info, "ref,+strand,1-8 circular ref,+strand,0-1");
        let (_, info) = generator.get_real_fragment(7, &mut rng_for_stream(27, 0)).unwrap();
        assert_eq!(info, "ref,+strand,1-8");
        assert!(generator.get_real_fragment(9, &mut rng_for_stream(49, 0)).is_none());
    }

    #[test]
    fn test_hairpin_readthrough() {
        // Each strand can only cross its own hairpin and must stop at the mirrored start.
        let mut generator = fragment_generator();
        generator.refs[0].hairpin_left = true;
        let (seq, info) = generator.get_real_fragment(20, &mut rng_for_stream(49, 0)).unwrap();
        assert_eq!(seq, b"TCGA");
        assert_eq!(info, "ref,-strand,0-2 hairpin ref,+strand,0-2");
        let (seq, info) = generator.get_real_fragment(20, &mut rng_for_stream(27, 0)).unwrap();
        assert_eq!(seq, b"GATTACAA");
        assert_eq!(info, "ref,+strand,0-8");

        generator.refs[0].hairpin_right = true;
        let (seq, info) = generator.get_real_fragment(20, &mut rng_for_stream(27, 0)).unwrap();
        assert_eq!(seq, b"ATTACAATTGTAAT");
        assert_eq!(info, "ref,+strand,1-8 hairpin ref,-strand,1-8");
        let (seq, info) = generator.get_real_fragment(10, &mut rng_for_stream(27, 0)).unwrap();
        assert_eq!(seq, b"ATTACAATTG");
        assert_eq!(info, "ref,+strand,1-8 hairpin ref,-strand,5-8");
    }

    #[test]
    fn test_full_and_disabled_adapters() {
        let mut generator = fragment_generator();
        let mut rng = rng_for_stream(42, 0);
        let (seq, _) = generator.build_fragment(&mut rng).unwrap();
        assert!(seq.starts_with(b"ACG") && seq.ends_with(b"GCA"));
        assert_eq!(seq.len(), 3 + 8 + 3);

        generator.start.rate = 0.0;
        generator.end.amount = 0.0;
        let (seq, _) = generator.build_fragment(&mut rng).unwrap();
        assert!(seq == b"GATTACAA" || seq == b"TTGTAATC");
    }

    #[test]
    fn test_perfect_read() {
        let fragment = b"AGCTTGGACTCGTAGACAGT";
        let read = sequence_fragment(fragment, 1.0, &ErrorModel::new("random"),
                                     &QScoreModel::new("ideal"), &mut rng_for_stream(42, 0));
        assert_eq!(read.sequence, fragment);
        assert_eq!(read.qualities.len(), fragment.len());
        assert_eq!(read.identity, 1.0);
    }

    #[test]
    fn test_read_percentages() {
        let args = ["badread", "simulate", "-r", "tests/data/test_ref_2.fasta", "-q", "1"];
        let Cli::Simulate(mut sim) = Cli::try_parse_from(args).unwrap() else { panic!() };
        for rates in [(0.0, 0.0, 100.0), (50.0, 100.0, 0.0)] {
            (sim.chimeras, sim.junk_reads, sim.random_reads) = rates;
            check_settings(&sim);
        }
        for rates in [(-1.0, 0.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, -1.0),
                      (f64::NAN, 0.0, 0.0), (0.0, f64::NAN, 0.0), (0.0, 0.0, f64::NAN),
                      (51.0, 0.0, 0.0), (0.0, 60.0, 41.0)] {
            (sim.chimeras, sim.junk_reads, sim.random_reads) = rates;
            assert!(std::panic::catch_unwind(|| check_settings(&sim)).is_err(), "{rates:?}");
        }
    }

    #[test]
    fn test_target_sizes() {
        let cases = [("10", 10), ("0.5x", 5), ("0.25X", 2), ("0.35X", 4),
                     ("1.25K", 1250), ("10.01m", 10010000), ("3.1g", 3100000000)];
        for (quantity, expected) in cases {
            assert_eq!(get_target_size(10, quantity), expected);
        }
    }

    #[test]
    #[should_panic(expected = "could not parse quantity")]
    fn test_invalid_quantity() {
        get_target_size(10, "2T");
    }

    #[test]
    #[should_panic(expected = "target read set size is zero")]
    fn test_zero_target_before_depth_adjustment() {
        let args = ["badread", "simulate", "-r", "tests/data/test_ref_1.fasta", "-l", "200,0",
                    "-q", "0.00001x"];
        let Cli::Simulate(sim) = Cli::try_parse_from(args).unwrap() else { panic!() };
        simulate(sim);
    }

    #[test]
    fn test_seeded_fastq_record() {
        let mut rng = rng_for_stream(42, 0);
        let fragment = b"ACGTGTTACGAGATCGTACGGTCGAATTCCGT";
        let read = sequence_fragment(fragment, 0.72, &ErrorModel::new("random"),
                                     &QScoreModel::new("ideal"), &mut rng);
        let mut output = Vec::new();
        let record = FastqRecord { read, id: rng.random(), info: "random_seq".to_owned(),
                                   fragment_len: fragment.len() };
        record.write_fastq(&mut output);
        assert_eq!(output, b"@7c5ea604-3458-6a6c-915e-48ca41ad0242 random_seq length=36 \
                             error-free_length=32 read_identity=72.500%\n\
                             ACGTGGGTTATCGGAGTCTACGACTGGAAATCCGGT\n+\n\
                             096.(##%+&#(('($'%&.+%##(\"&/%\"%01%#'\n");
    }

    #[test]
    fn test_trimmed_empty_read() {
        let mut rng = rng_for_stream(0, 0);
        let read = sequence_fragment(b"T", 0.55, &ErrorModel::new("random"),
                                     &QScoreModel::new("ideal"), &mut rng);
        assert!(read.sequence.is_empty() && read.qualities.is_empty());
    }

    #[test]
    fn test_attempt_order() {
        // Make the first worker wait until another has finished the second attempt.
        let barrier = std::sync::Barrier::new(2);
        let generate = |attempt| {
            if attempt == 1 || attempt == 3 {
                barrier.wait();
            }
            attempt
        };
        let mut attempts = Vec::new();
        run_attempts(2, generate, |attempt| {
            attempts.push(attempt);
            attempts.len() == 50
        });
        assert_eq!(attempts, (1..=50).collect::<Vec<_>>());
    }

    #[test]
    fn test_glitch_limits() {
        // Positive means below one give a geometric draw of exactly one base.
        let mut rng = rng_for_stream(42, 0);
        let seq = b"ACGTAC".to_vec();
        assert_eq!(add_glitches(seq.clone(), [0.0, 1.0, 1.0], &mut rng), seq);
        assert_eq!(add_glitches(seq.clone(), [0.5, 0.0, 0.5], &mut rng), b"AGA");
        let longer = add_glitches(seq.clone(), [0.5, 0.5, 0.0], &mut rng);
        assert_eq!(longer.len(), 2 * seq.len() - 1);
        assert_eq!(longer.into_iter().step_by(2).collect::<Vec<_>>(), seq);
    }

    #[test]
    fn test_geometric_mean() {
        let mut rng = rng_for_stream(27, 0);
        let total: usize = (0..10_000).map(|_| glitch_length(3.0, &mut rng)).sum();
        assert!((total as f64 / 10_000.0 - 3.0).abs() < 0.15);
        assert_eq!(glitch_length(f64::MAX, &mut rng), usize::MAX);
    }

    #[test]
    fn test_seeded_glitches() {
        let mut rng = rng_for_stream(27, 0);
        let seq = add_glitches(b"ACGT".repeat(7), [5.0, 3.0, 2.0], &mut rng);
        assert_eq!(seq, b"ACGTAGTGTCTTCGTGCAAGCGGTACTACGTACTTTGT");
    }

    #[test]
    fn test_single_contig_ignores_depth() {
        let mut refs = load_fasta(Path::new("tests/data/test_alignment_ref.fasta"));
        refs[0].depth = 0.0;
        let weights = get_ref_contig_weights(&refs);
        assert_eq!(rng_for_stream(42, 0).sample(&weights), 0);
    }

    #[test]
    #[should_panic(expected = "--start_adapter rate must be between 0 and 100")]
    fn test_invalid_adapter_rate() {
        Adapter::new("-1,0", "ACG", "start");
    }

    #[test]
    #[should_panic(expected = "--end_adapter amount must be between 0 and 100")]
    fn test_invalid_adapter_amount() {
        Adapter::new("0,101", "ACG", "end");
    }

    #[test]
    fn test_random_adapters() {
        let mut rng = rng_for_stream(27, 0);
        let mut start = Adapter::new("90,60", "22", "start");
        let mut end = Adapter::new("50,20", "15", "end");
        start.build_sequence(&mut rng);
        end.build_sequence(&mut rng);
        assert_eq!(start.sequence.len(), 22);
        assert_eq!(end.sequence.len(), 15);
        assert!(only_acgt(&start.sequence) && only_acgt(&end.sequence));
    }

    #[test]
    fn test_weights_use_both_depth_and_length() {
        // C is twice as long as D at equal depth. E is half as long as F at four times the
        // depth. Both references should therefore give identical draws with the same seed.
        let first = load_fasta(Path::new("tests/data/test_ref_3.fasta"));
        let second = load_fasta(Path::new("tests/data/test_ref_4.fasta"));
        let first_weights = get_ref_contig_weights(&first);
        let second_weights = get_ref_contig_weights(&second);
        let mut first_rng = rng_for_stream(42, 0);
        let mut second_rng = rng_for_stream(42, 0);
        for _ in 0..100 {
            assert_eq!(first_rng.sample(&first_weights), second_rng.sample(&second_weights));
        }
    }

    #[test]
    fn test_weighted_contig_order() {
        let refs = load_fasta(Path::new("tests/data/test_ref_2.fasta"));
        let weights = get_ref_contig_weights(&refs);
        let mut rng = rng_for_stream(42, 0);
        let names: Vec<_> = (0..16).map(|_| {
            refs.get_index(rng.sample(&weights)).unwrap().0.as_str()
        }).collect();
        assert_eq!(names.concat(), "BBBBABBBAABBBABA");
    }

    #[test]
    fn test_depth_adjustment() {
        let lengths = FragmentLengths::new("160,130");
        for bias in [false, true] {
            let mut rng = rng_for_stream(52, 0);
            let mut refs = load_fasta(Path::new("tests/data/test_ref_5.fasta"));
            adjust_depths(&mut refs, &lengths, bias, &mut rng);
            assert_eq!(refs["G"].depth, 1.0);
            if bias {
                assert_eq!(refs["H"].depth, 100.0);
            } else {
                // Only about one thirtieth of the sampled bases fit on the short contig.
                assert!((2700.0..3300.0).contains(&refs["H"].depth));
            }
        }
    }

    #[test]
    fn test_depth_adjustment_matches_direct_sums() {
        let lengths = FragmentLengths::new("160,130");
        let mut expected_rng = rng_for_stream(42, 0);
        let mut total = 0_u128;
        let mut linear = 0_u128;
        let mut circular = 0_u128;
        for _ in 0..100_000 {
            let length = lengths.get_fragment_length(&mut expected_rng) as u128;
            total += length;
            linear += length.min(50);
            if length <= 50 {
                circular += length;
            }
        }
        let next_draw = expected_rng.random::<u64>();
        for bias in [false, true] {
            let mut refs = load_fasta(Path::new("tests/data/test_ref_5.fasta"));
            refs["G"].sequence.truncate(50);
            refs["G"].circular = false;
            let mut rng = rng_for_stream(42, 0);
            adjust_depths(&mut refs, &lengths, bias, &mut rng);
            assert_eq!(refs["G"].depth, total as f64 / linear as f64);
            let ratio = if bias { 1.0 } else { total as f64 / circular as f64 };
            assert_eq!(refs["H"].depth, 100.0 * ratio);
            assert_eq!(rng.random::<u64>(), next_draw);
        }
    }

    #[test]
    fn test_progress() {
        assert_eq!(progress_percent(350, 1200), 29.1);
        assert_eq!(progress_percent(1528, 1200), 100.0);
        assert_eq!(progress_message(1, 350, 29.1), "\rSimulating: 1 read   350 bp  29.1%");
        assert_eq!(progress_message(5, 1528, 100.0), "\rSimulating: 5 reads  1,528 bp  100.0%");
    }
}
