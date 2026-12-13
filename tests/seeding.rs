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


fn simulate(seed: Option<u64>) -> (u64, Vec<u8>) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_badread"));
    command.args(["simulate", "--reference", "tests/data/test_ref_2.fasta", "--quantity", "2k",
                  "--length", "300,180", "--error_model", "random", "--qscore_model", "ideal",
                  "--start_adapter_seq", "20", "--start_adapter", "100,100"]);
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
    let (seed, reads) = simulate(None);
    assert_eq!(simulate(Some(seed)), (seed, reads));
}

#[test]
fn test_full_seed_range() {
    let (seed, reads) = simulate(Some(u64::MAX));
    assert_eq!(seed, u64::MAX);
    assert_ne!(reads, simulate(Some(u32::MAX.into())).1);
    assert_eq!(simulate(Some(0)).0, 0);
}
