// Check seed reporting and replay across separate Badread processes.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.

use std::process::Command;


fn simulation(args: &[&str]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_badread"));
    command.args(["simulate", "--error_model", "random"]).args(args);
    command
}


fn simulate(seed: Option<u64>, threads: usize) -> (u64, Vec<u8>) {
    let mut command = simulation(&["--reference", "tests/data/test_ref_2.fasta", "--quantity", "2k",
                                   "--length", "300,180", "--qscore_model", "ideal",
                                   "--start_adapter_seq", "20", "--start_adapter", "100,100"]);
    command.arg("--threads").arg(threads.to_string());
    if let Some(seed) = seed {
        command.arg("--seed").arg(seed.to_string());
    }
    let output = command.output().unwrap();
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{stderr}");
    assert!(output.stdout.starts_with(b"@"));
    let reported = stderr.lines().find_map(|s| s.strip_prefix("Random seed: ")).unwrap();
    (reported.parse().unwrap(), output.stdout)
}


#[test]
fn test_replay_generated_seed() {
    let (seed, reads) = simulate(None, 1);
    assert_eq!(simulate(Some(seed), 4), (seed, reads));
}

#[test]
fn test_full_seed_range() {
    let (seed, reads) = simulate(Some(u64::MAX), 1);
    assert_eq!(seed, u64::MAX);
    assert_ne!(reads, simulate(Some(u32::MAX.into()), 1).1);
    assert_eq!(simulate(Some(0), 1).0, 0);
}

#[test]
fn test_progress_updates() {
    let output = simulation(&["-r", "tests/data/test_ref_2.fasta", "-s", "42", "-q", "110k",
                              "-l", "101,0", "-i", "100,100,0", "--qscore_model", "random",
                              "--chimeras", "0", "--glitches", "0,0,0", "--no_adapters"])
                 .output().unwrap();
    assert!(output.status.success());
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert_eq!(stderr.matches("\rSimulating:").count(), 1001);
    assert!(stderr.contains("\rSimulating: 0 reads  0 bp  0.0%"));
    assert!(stderr.trim_end().ends_with("100.0%"));
}

#[test]
fn test_no_adapters() {
    let args = ["-r", "tests/data/test_ref_2.fasta", "-q", "10k", "-l", "300,0", "-s", "42",
                "--chimeras", "50", "--qscore_model", "random"];
    let expected = simulation(&args).args(["--start_adapter_seq", "", "--end_adapter_seq", ""])
                                    .output().unwrap();
    let actual = simulation(&args).arg("--no_adapters").output().unwrap();
    assert!(expected.status.success() && actual.status.success());
    assert!(String::from_utf8_lossy(&expected.stdout).contains(" chimera "));
    assert_eq!(actual.stdout, expected.stdout);
    assert_eq!(actual.stderr, expected.stderr);
}

#[test]
fn test_chimera_with_hairpins() {
    let output = simulation(&["-r", "tests/data/hairpin.fasta", "-l", "205,0", "-s", "1",
                              "-q", "1", "--chimeras", "50", "--qscore_model", "random"])
                 .output().unwrap();
    assert!(output.status.success());
    let reads = String::from_utf8(output.stdout).unwrap();
    assert!(reads.lines().next().unwrap().contains(
        " left,-strand,0-115 hairpin left,+strand,0-90 chimera \
         right,+strand,130-153 hairpin right,-strand,130-153 length="));
}

#[test]
fn test_empty_attempts() {
    // Glitches leave one base per fragment. Attempt two trims to an empty read.
    let simulate = |threads| {
        let mut command = simulation(&["-t", threads, "--seed", "42", "--quantity", "2",
                                       "--reference", "tests/data/test_ref_2.fasta",
                                       "--length", "101,0", "--glitches", "1,0,1000000",
                                       "--identity", "51,51,0", "--qscore_model", "ideal"]);
        let output = command.output().unwrap();
        assert!(output.status.success());
        String::from_utf8(output.stdout).unwrap()
    };
    let reads = simulate("1");
    assert_eq!(reads.lines().count(), 8);
    assert!(reads.lines().nth(4).unwrap().contains("B,-strand,5883-5984"));
    assert_eq!(simulate("4"), reads);
}

#[test]
fn test_fragment_failure_at_target() {
    // The first eight reads total exactly 3,900 bp. The next attempt fails.
    let simulate = |threads, quantity| {
        let mut command = simulation(&["-t", threads, "--seed", "52", "--quantity", quantity,
                                       "--reference", "tests/data/test_ref_5.fasta",
                                       "--length", "500,400", "--qscore_model", "random"]);
        command.output().unwrap()
    };
    let expected = simulate("1", "3900");
    assert!(expected.status.success());
    assert_eq!(expected.stdout.iter().filter(|&&b| b == b'\n').count(), 8 * 4);
    for threads in ["2", "4"] {
        let exact = simulate(threads, "3900");
        assert!(exact.status.success());
        assert_eq!(exact.stdout, expected.stdout);

        let failed = simulate(threads, "3901");
        assert_eq!(failed.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&failed.stderr).contains("failed to generate"));
        assert_eq!(failed.stdout, expected.stdout);
    }
}
