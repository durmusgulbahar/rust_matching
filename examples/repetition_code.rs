//! A distance-d repetition code under bit-flip noise, built edge by edge: samples errors,
//! decodes them and counts logical errors.
//!
//!     cargo run --release --example repetition_code [d] [p] [shots]
//!
//! Bit i is the edge between checks i - 1 and i; the end bits are boundary edges, and
//! bit 0 carries the logical observable. A shot fails when the correction and the error
//! differ by a logical flip.
//!
//! A check: matching is optimal here, so a shot fails exactly when more than half the
//! bits flip. For d = 3 and p = 0.1 that is 3p² − 2p³ = 0.028; 200,000 shots give 0.0281.

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rust_matching::{Matching, MergeStrategy};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let arg = |i: usize, default: &str| std::env::args().nth(i).unwrap_or(default.into());
    let d: usize = arg(1, "11").parse().map_err(|_| "bad d")?;
    let p: f64 = arg(2, "0.1").parse().map_err(|_| "bad p")?;
    let shots: usize = arg(3, "100000").parse().map_err(|_| "bad shots")?;
    let checks = d - 1;
    let w = ((1.0 - p) / p).ln(); // the weight of an error of probability p

    let mut m = Matching::new();
    m.add_boundary_edge(0, &[0], w, Some(p), MergeStrategy::Disallow)?;
    for i in 1..checks {
        m.add_edge(i - 1, i, &[], w, Some(p), MergeStrategy::Disallow)?;
    }
    m.add_boundary_edge(checks - 1, &[], w, Some(p), MergeStrategy::Disallow)?;

    let mut rng = StdRng::seed_from_u64(1);
    let mut failures = 0;
    for _ in 0..shots {
        // Flip each bit with probability p; a check fires when one neighbouring bit flipped.
        let flips: Vec<bool> = (0..d).map(|_| rng.r#gen::<f64>() < p).collect();
        let events: Vec<usize> = (0..checks).filter(|&c| flips[c] != flips[c + 1]).collect();
        let predicted = m.decode(&events)?;
        failures += (predicted != flips[0] as u64) as usize;
    }
    println!(
        "d = {d}, p = {p}: {failures} logical errors in {shots} shots ({:.2e})",
        failures as f64 / shots as f64
    );
    Ok(())
}
