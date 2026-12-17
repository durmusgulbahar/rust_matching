//! Decodes a file of shots: the Rust side of `benches/compare_pymatching.py`.
//!
//!     decode_shots MODEL.dem SHOTS.b8 DETECTORS OUT.txt [correlated]
//!
//! `SHOTS.b8` is Stim's bit-packed format: per shot, DETECTORS bits, little-endian, padded
//! to whole bytes. Writes each shot's predicted observable mask as a line of `OUT.txt`,
//! and prints the decoding time (unpacking included) in seconds.

use rust_matching::{Dem, Matching};
use std::io::Write;
use std::time::Instant;

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 5 {
        return Err("usage: decode_shots MODEL.dem SHOTS.b8 DETECTORS OUT.txt [correlated]".into());
    }
    let read = |p: &str| std::fs::read(p).map_err(|e| format!("{p}: {e}"));
    let dem: Dem = String::from_utf8(read(&args[1])?)
        .map_err(|e| e.to_string())?
        .parse()?;
    let bytes = read(&args[2])?;
    let detectors: usize = args[3].parse().map_err(|_| "bad DETECTORS")?;
    let correlated = args.get(5).is_some_and(|a| a == "correlated");
    let mut m = if correlated {
        Matching::from_dem_with_correlations(&dem)?
    } else {
        Matching::from_dem(&dem)?
    };
    m.decode(&[])?; // builds the decoder, as PyMatching does before timing starts
    let per_shot = detectors.div_ceil(8);
    let start = Instant::now();
    let mut events = Vec::new();
    let mut predictions = Vec::with_capacity(bytes.len() / per_shot.max(1));
    for shot in bytes.chunks(per_shot.max(1)) {
        events.clear();
        for (i, &byte) in shot.iter().enumerate() {
            let mut b = byte;
            while b != 0 {
                events.push(i * 8 + b.trailing_zeros() as usize);
                b &= b - 1;
            }
        }
        predictions.push(if correlated {
            m.decode_correlated(&events)?
        } else {
            m.decode(&events)?
        });
    }
    let seconds = start.elapsed().as_secs_f64();
    let mut out =
        std::io::BufWriter::new(std::fs::File::create(&args[4]).map_err(|e| e.to_string())?);
    for p in predictions {
        writeln!(out, "{p}").map_err(|e| e.to_string())?;
    }
    println!("{seconds}");
    Ok(())
}
