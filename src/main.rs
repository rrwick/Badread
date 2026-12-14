// Badread's command line. Each command checks its settings before loading its inputs.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

#![forbid(unsafe_code)]

use clap::{Args, Parser, crate_version};
use std::num::NonZeroU16;
use std::path::PathBuf;

mod alignment;
mod error_model;
mod fragment_lengths;
mod identities;
mod misc;
mod qscore_model;
mod quickhist;
mod random;
mod settings;
mod simulate;


#[derive(Parser)]
#[command(name = "Badread", bin_name = "badread", version = concat!("v", crate_version!()),
          about, disable_help_subcommand = true, propagate_version = true, rename_all = "snake_case")]
enum Cli {
    /// Generate fake long reads
    #[command(display_name = "Badread", arg_required_else_help = true)]
    Simulate(SimulateArgs),

    /// Build a Badread error model
    #[command(display_name = "Badread", arg_required_else_help = true)]
    ErrorModel(ErrorModelArgs),

    /// Build a Badread qscore model
    #[command(display_name = "Badread", arg_required_else_help = true)]
    QscoreModel(QScoreModelArgs),
}


#[derive(Args)]
#[command(rename_all = "snake_case")]
struct SimulateArgs {
    /// Reference FASTA file (can be gzipped)
    #[arg(short, long, help_heading = "Required arguments")]
    reference: PathBuf,

    /// Number of bases (e.g. 500K, 250M, 1.5G) or relative depth (e.g. 25x)
    #[arg(short, long, help_heading = "Required arguments")]
    quantity: String,

    /// Fragment length distribution (mean and stdev)
    #[arg(short, long, default_value = "15000,13000", help_heading = "Simulation parameters")]
    length: String,

    /// Identity distribution (mean,max,stdev for beta or mean,stdev for normal qscore)
    #[arg(short, long, default_value = "95,99,2.5", help_heading = "Simulation parameters")]
    identity: String,

    /// nanopore2018, nanopore2020, nanopore2023, pacbio2016, pacbio2021, random or a model filename
    #[arg(long, default_value = "nanopore2023", help_heading = "Simulation parameters")]
    error_model: String,

    /// nanopore2018, nanopore2020, nanopore2023, pacbio2016, pacbio2021, random, ideal or a model filename
    #[arg(long, default_value = "nanopore2023", help_heading = "Simulation parameters")]
    qscore_model: String,

    /// Unsigned 64-bit seed for deterministic output (default: randomly chosen)
    #[arg(short, long, help_heading = "Simulation parameters")]
    seed: Option<u64>,

    /// Number of read simulation threads (seeded output is independent of thread count)
    #[arg(short, long, default_value = "1", help_heading = "Simulation parameters")]
    threads: NonZeroU16,

    /// Adapter parameters for read starts (rate and amount, both as percentages)
    #[arg(long, default_value = "90,60", help_heading = "Adapters")]
    start_adapter: String,

    /// Adapter parameters for read ends (rate and amount, both as percentages)
    #[arg(long, default_value = "50,20", help_heading = "Adapters")]
    end_adapter: String,

    /// Adapter sequence for read starts, or a length for a random sequence
    #[arg(long, default_value = "AATGTACTTCGTTCAGTTACGTATTGCT", help_heading = "Adapters",
          default_value_if("no_adapters", "true", ""))]
    start_adapter_seq: String,

    /// Adapter sequence for read ends, or a length for a random sequence
    #[arg(long, default_value = "GCAATACGTAACTGAACGAAGT", help_heading = "Adapters",
          default_value_if("no_adapters", "true", ""))]
    end_adapter_seq: String,

    /// Disable adapters at read ends and chimera junctions
    #[arg(long, help_heading = "Adapters",
          conflicts_with_all = ["start_adapter", "end_adapter",
                                "start_adapter_seq", "end_adapter_seq"])]
    no_adapters: bool,

    /// Percentage of reads that will be low-complexity junk
    #[arg(long, default_value_t = 1.0, help_heading = "Problems")]
    junk_reads: f64,

    /// Percentage of reads that will be random sequence
    #[arg(long, default_value_t = 1.0, help_heading = "Problems")]
    random_reads: f64,

    /// Percentage at which separate fragments join together
    #[arg(long, default_value_t = 1.0, help_heading = "Problems")]
    chimeras: f64,

    /// Read glitch parameters (rate, size and skip)
    #[arg(long, default_value = "10000,25,25", help_heading = "Problems")]
    glitches: String,

    /// Allow the loss of small circular plasmids when fragment lengths are too high
    #[arg(long, help_heading = "Problems")]
    small_plasmid_bias: bool,
}


#[derive(Args)]
struct ModelInputs {
    /// Reference FASTA file (can be gzipped)
    #[arg(short, long, help_heading = "Required arguments")]
    reference: PathBuf,

    /// FASTQ of real reads (can be gzipped)
    #[arg(short = 'R', long, help_heading = "Required arguments")]
    reads: PathBuf,

    /// PAF alignment with cg and AS tags (can be gzipped)
    #[arg(short, long, help_heading = "Required arguments")]
    alignment: PathBuf,

    /// Only use this many alignments when generating the model (default: all)
    #[arg(long = "max_alignments")]
    max_alignments: Option<usize>,
}


#[derive(Args)]
#[command(rename_all = "snake_case")]
struct ErrorModelArgs {
    #[command(flatten)]
    inputs: ModelInputs,

    /// Error model k-mer size (must be at least 3)
    #[arg(long, default_value_t = 7)]
    k_size: usize,

    /// Save up to this many alternatives for each k-mer
    #[arg(long, default_value_t = 25)]
    max_alt: usize,
}


#[derive(Args)]
#[command(rename_all = "snake_case")]
struct QScoreModelArgs {
    #[command(flatten)]
    inputs: ModelInputs,

    /// Qscore model k-mer size (must be odd)
    #[arg(long, default_value_t = 9)]
    k_size: usize,

    /// Collapse longer deletion runs to this length
    #[arg(long, default_value_t = 6)]
    max_del: usize,

    /// Exclude CIGARs with fewer occurrences
    #[arg(long, default_value_t = 100)]
    min_occur: usize,

    /// Limit the model to this many CIGARs
    #[arg(long, default_value_t = 10000)]
    max_output: usize,
}


fn main() {
    if std::env::args_os().len() == 1 {
        use clap::CommandFactory;
        eprint!("{}", Cli::command().render_help());
        std::process::exit(1);
    }
    match Cli::parse() {
        Cli::Simulate(args)    => simulate::simulate(args),
        Cli::ErrorModel(args)  => error_model::error_model(args),
        Cli::QscoreModel(args) => qscore_model::qscore_model(args),
    }
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_simulation_defaults() {
        let args = ["badread", "simulate", "--reference", "file", "--quantity", "1x"];
        let Cli::Simulate(sim) = Cli::try_parse_from(args).unwrap() else { panic!() };
        assert_eq!(sim.identity, "95,99,2.5");
        assert_eq!(sim.length, "15000,13000");
        assert_eq!(sim.error_model, "nanopore2023");
        assert_eq!(sim.qscore_model, "nanopore2023");
        assert_eq!(sim.seed, None);
        assert_eq!(sim.threads.get(), 1);
        assert!(!sim.small_plasmid_bias);

        let repeated_seed = args.into_iter().chain(["--seed", "1", "--seed", "2"]);
        let abbreviated = ["badread", "simulate", "--ref", "a", "--quantity", "1x"];
        assert!(Cli::try_parse_from(repeated_seed).is_err());
        assert!(Cli::try_parse_from(abbreviated).is_err());
        assert!(Cli::try_parse_from(["badread", "plot"]).is_err());
    }

    #[test]
    fn test_simulation_short_options() {
        let args = ["badread", "simulate", "-r", "ref.fa", "-q", "50x", "-l", "300,180",
                    "-i", "20,3", "-s", "42", "-t", "8"];
        let Cli::Simulate(sim) = Cli::try_parse_from(args).unwrap() else { panic!() };
        assert_eq!(sim.reference, PathBuf::from("ref.fa"));
        assert_eq!(sim.quantity, "50x");
        assert_eq!(sim.length, "300,180");
        assert_eq!(sim.identity, "20,3");
        assert_eq!(sim.seed, Some(42));
        assert_eq!(sim.threads.get(), 8);
    }

    #[test]
    fn test_simulation_threads() {
        let args = ["badread", "simulate", "--reference", "file", "--quantity", "1x"];
        for flag in ["-t", "--threads"] {
            let command = args.into_iter().chain([flag, "4"]);
            let Cli::Simulate(sim) = Cli::try_parse_from(command).unwrap() else { panic!() };
            assert_eq!(sim.threads.get(), 4);
            assert!(Cli::try_parse_from(args.into_iter().chain([flag, "0"])).is_err());
        }
    }

    #[test]
    fn test_no_adapters_conflicts() {
        let args = ["badread", "simulate", "-r", "ref.fa", "-q", "1x", "--no_adapters"];
        for option in [["--start_adapter", "90,60"], ["--end_adapter", "50,20"],
                       ["--start_adapter_seq", ""], ["--end_adapter_seq", ""]] {
            let command = args.into_iter().chain(option);
            let error = Cli::try_parse_from(command).err().unwrap();
            assert_eq!(error.kind(), clap::error::ErrorKind::ArgumentConflict);
        }
    }

    #[test]
    fn test_model_short_options() {
        for command in ["error_model", "qscore_model"] {
            let args = ["badread", command, "-r", "ref.fa", "-R", "reads.fq", "-a", "reads.paf"];
            let inputs = match Cli::try_parse_from(args).unwrap() {
                Cli::ErrorModel(args)  => args.inputs,
                Cli::QscoreModel(args) => args.inputs,
                Cli::Simulate(_)       => panic!(),
            };
            assert_eq!(inputs.reference, PathBuf::from("ref.fa"));
            assert_eq!(inputs.reads, PathBuf::from("reads.fq"));
            assert_eq!(inputs.alignment, PathBuf::from("reads.paf"));
        }
    }

    #[test]
    fn test_model_defaults() {
        let inputs = ["--reference", "a", "--reads", "b", "--alignment", "c"];
        let args = ["badread", "error_model"].into_iter().chain(inputs);
        let Cli::ErrorModel(error) = Cli::try_parse_from(args).unwrap() else { panic!() };
        assert_eq!((error.k_size, error.max_alt), (7, 25));

        let args = ["badread", "qscore_model"].into_iter().chain(inputs);
        let Cli::QscoreModel(qscore) = Cli::try_parse_from(args).unwrap() else { panic!() };
        assert_eq!((qscore.k_size, qscore.max_del, qscore.min_occur, qscore.max_output),
                   (9, 6, 100, 10000));
        assert_eq!(qscore.inputs.max_alignments, None);
    }
}
