// Terminal histograms for fragment lengths, bases and identities.

// Copyright 2018-2026 Ryan Wick (rrwick@gmail.com)
// https://github.com/rrwick/Badread

// This file is part of Badread. Badread is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by the Free Software Foundation,
// either version 3 of the License, or (at your option) any later version. Badread is distributed
// in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
// details. You should have received a copy of the GNU General Public License along with Badread.
// If not, see <http://www.gnu.org/licenses/>.
//
// This is a modified reimplementation of the quickhist Python script (github.com/nk412/quickhist).
// Original license follows:
//
// Copyright (c) 2015 Nagarjuna Kumarappan
//
// Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
// associated documentation files (the "Software"), to deal in the Software without restriction,
// including without limitation the rights to use, copy, modify, merge, publish, distribute,
// sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all copies or
// substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT
// NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
// NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
// DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT
// OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//
// Author: Nagarjuna Kumarappan <nagarjuna.412@gmail.com>

use terminal_size::{Width, terminal_size_of};


fn bins() -> usize {
    match terminal_size_of(std::io::stderr()) {
        Some((Width(width), _)) if width > 120 => 100,
        _                                      => 50,
    }
}


// The density's normalising constant cancels when rescaling to the plot height.
// Subtract the largest log density before exponentiating to avoid underflow.
fn draw_hist(log_density: &[f64], start: usize, end: usize, label: &str, ticks: bool) -> String {
    let height = 8;
    let max = log_density.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let bars: Vec<_> = log_density.iter().map(|v| (v - max).exp() * height as f64).collect();

    let mut plot = String::new();
    let mut letters = "  ".chars().chain(label.chars());
    for row in 0..height {
        plot.push(letters.next().unwrap_or(' '));
        plot.push_str(" │");
        for bar in &bars {
            let amount = bar - (height - row - 1) as f64;
            plot.push(if amount > 0.75 {
                '▌'
            } else if amount > 0.25 && amount < 0.75 {
                '▖'
            } else {
                ' '
            });
        }
        plot.push('\n');
    }

    plot.push_str("  ├");
    let mut labels = format!("  {start}");
    for i in 1..=bars.len() {
        if i % 10 == 0 {
            plot.push(if i == bars.len() { '┐' } else { '┬' });
            let tick = start + i * (end - start) / bars.len();
            labels.push_str(&" ".repeat((i + 2).saturating_sub(labels.len())));
            labels.push_str(&tick.to_string());
        } else {
            plot.push('─');
        }
    }
    plot.push('\n');
    if ticks {
        plot.push_str(&labels);
        plot.push('\n');
    }
    plot
}


pub fn quickhist_gamma(shape: f64, rate: f64, n50: usize) {
    let end = (n50 * 3).div_ceil(2000) * 2000;
    let bins = bins();
    let mut frags = Vec::with_capacity(bins);
    let mut bases = Vec::with_capacity(bins);
    for i in 0..bins {
        let x = (i as f64 + 0.5) * end as f64 / bins as f64;
        frags.push(-x * rate + (shape - 1.0) * x.ln());
        bases.push(-x * rate + shape * x.ln());
    }
    eprint!("{}", draw_hist(&frags, 0, end, "frags", false));
    eprint!("{}", draw_hist(&bases, 0, end, "bases", true));
}


pub fn quickhist_beta(a: f64, b: f64, max: f64) {
    let bins = bins();
    let bin_size = 50.0 / bins as f64;
    let density: Vec<_> = (0..bins).map(|i| {
        // As in quickhist.py, rescale the right edge before subtracting half a bin.
        let x = (50.0 + (i + 1) as f64 * bin_size) / 100.0 / max - bin_size / 200.0;
        if x < 1.0 {
            (a - 1.0) * x.ln() + (b - 1.0) * (1.0 - x).ln()
        } else {
            f64::NEG_INFINITY
        }
    }).collect();
    eprint!("{}", draw_hist(&density, 50, 100, "", true));
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_plot_dimensions() {
        for width in [50, 100] {
            let plot = draw_hist(&vec![0.0; width], 50, 100, "bases", true);
            assert_eq!(plot.lines().count(), 10);
            assert_eq!(plot.lines().next().unwrap().chars().count(), width + 3);
            assert!(plot.lines().nth(2).unwrap().starts_with("b │▌"));
            assert!(plot.ends_with("100\n"));
        }
    }
}
