//! Decodes a file of shots: the Rust side of `benches/compare_pymatching.py` and
//! `benches/detailed.py`.
//!
//!     decode_shots MODEL.dem SHOTS.b8 DETECTORS OUT.txt [correlated] [--repeats N]
//!                  [--threads T] [--latency]
//!
//! `SHOTS.b8` is Stim's bit-packed format: per shot, DETECTORS bits, little-endian, padded
//! to whole bytes. Writes each shot's predicted observable mask as a line of `OUT.txt` and
//! prints a JSON line:
//! - `load_s`: from model text to a ready decoder (parse, build, first decode);
//! - `decode_s`: each repeat's time to unpack and decode every shot;
//! - on Linux, `peak_rss_bytes`: the peak memory of this process (`VmHWM`);
//! - with `--latency` (one thread): per-shot decoding times in nanoseconds, as
//!   percentiles p50, p90, p99, p99.9 and the maximum, from the first repeat.
//!
//! With `--threads T`, the shots are split into T contiguous parts, each decoded by its
//! own clone of the decoder (the graph is shared).

use rust_matching::{Dem, Matching};
use std::io::Write;
use std::time::Instant;

fn unpack(shot: &[u8], events: &mut Vec<usize>) {
    events.clear();
    for (i, &byte) in shot.iter().enumerate() {
        let mut b = byte;
        while b != 0 {
            events.push(i * 8 + b.trailing_zeros() as usize);
            b &= b - 1;
        }
    }
}

/// Predictions and per-shot times (if `latency`).
type Decoded = (Vec<u64>, Vec<u64>);

fn run(
    m: &mut Matching,
    shots: &[&[u8]],
    correlated: bool,
    latency: bool,
) -> Result<Decoded, rust_matching::Error> {
    let mut events = Vec::new();
    let mut predictions = Vec::with_capacity(shots.len());
    let mut times = Vec::with_capacity(if latency { shots.len() } else { 0 });
    for shot in shots {
        let t = latency.then(Instant::now);
        unpack(shot, &mut events);
        predictions.push(if correlated {
            m.decode_correlated(&events)?
        } else {
            m.decode(&events)?
        });
        if let Some(t) = t {
            times.push(t.elapsed().as_nanos() as u64);
        }
    }
    Ok((predictions, times))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 5 {
        return Err(
            "usage: decode_shots MODEL.dem SHOTS.b8 DETECTORS OUT.txt [correlated] \
                    [--repeats N] [--threads T] [--latency]"
                .into(),
        );
    }
    let flag = |name: &str| args.iter().position(|a| a == name);
    let value = |name: &str, default: usize| -> Result<usize, String> {
        flag(name).map_or(Ok(default), |i| {
            args.get(i + 1)
                .and_then(|v| v.parse().ok())
                .ok_or(format!("bad {name}"))
        })
    };
    let correlated = args.iter().any(|a| a == "correlated");
    let repeats = value("--repeats", 1)?.max(1);
    let threads = value("--threads", 1)?.max(1);
    let latency = flag("--latency").is_some() && threads == 1;
    let read = |p: &str| std::fs::read(p).map_err(|e| format!("{p}: {e}"));
    let text = String::from_utf8(read(&args[1])?).map_err(|e| e.to_string())?;
    let bytes = read(&args[2])?;
    let detectors: usize = args[3].parse().map_err(|_| "bad DETECTORS")?;

    let start = Instant::now();
    let dem: Dem = text.parse()?;
    let mut m = if correlated {
        Matching::from_dem_with_correlations(&dem)?
    } else {
        Matching::from_dem(&dem)?
    };
    m.decode(&[])?; // the decoder is built on the first decode
    let load_s = start.elapsed().as_secs_f64();

    let shots: Vec<&[u8]> = bytes.chunks(detectors.div_ceil(8).max(1)).collect();
    let mut decode_s = Vec::new();
    let mut predictions = Vec::new();
    let mut times = Vec::new();
    for r in 0..repeats {
        let start = Instant::now();
        let (p, t) = if threads == 1 {
            run(&mut m, &shots, correlated, latency && r == 0)?
        } else {
            let part = shots.len().div_ceil(threads).max(1);
            let results: Vec<Result<Decoded, rust_matching::Error>> = std::thread::scope(|s| {
                let handles: Vec<_> = shots
                    .chunks(part)
                    .map(|chunk| {
                        let mut mine = m.clone();
                        s.spawn(move || run(&mut mine, chunk, correlated, false))
                    })
                    .collect();
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            let mut all = Vec::with_capacity(shots.len());
            for r in results {
                all.extend(r?.0);
            }
            (all, Vec::new())
        };
        decode_s.push(start.elapsed().as_secs_f64());
        if r == 0 {
            predictions = p;
            times = t;
        }
    }

    let mut out =
        std::io::BufWriter::new(std::fs::File::create(&args[4]).map_err(|e| e.to_string())?);
    for p in &predictions {
        writeln!(out, "{p}").map_err(|e| e.to_string())?;
    }
    let mut json = format!("{{\"load_s\": {load_s}, \"decode_s\": {decode_s:?}");
    // Linux: the peak memory of this program. (`ru_maxrss` from `wait4` would carry over the
    // parent's peak across `exec`.)
    if let Some(kb) = std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find_map(|l| l.strip_prefix("VmHWM:"))
                .and_then(|v| v.trim().trim_end_matches("kB").trim().parse::<u64>().ok())
        })
    {
        json += &format!(", \"peak_rss_bytes\": {}", kb * 1024);
    }
    if !times.is_empty() {
        times.sort_unstable();
        let q = |f: f64| times[((times.len() - 1) as f64 * f).round() as usize];
        json += &format!(
            ", \"latency_ns\": [{}, {}, {}, {}, {}]",
            q(0.5),
            q(0.9),
            q(0.99),
            q(0.999),
            times[times.len() - 1]
        );
    }
    println!("{json}}}");
    Ok(())
}
