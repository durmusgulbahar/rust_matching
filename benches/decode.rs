//! Decoding speed on surface code memory experiments, d = 5 to 21 (`benches/data`, made
//! by `gen_dems.py` with Stim). Shots are sampled from each model with a fixed seed.
//!
//!     cargo bench
//!
//! Times are per batch of shots; Criterion also reports shots per second. To compare
//! with PyMatching on the same shots and machine, see `benches/compare_pymatching.py`.

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use flate2::read::GzDecoder;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rust_matching::dem::{OBSERVABLE_BIT, SEPARATOR};
use rust_matching::{Dem, DemInstruction, Matching};
use std::io::Read;
use std::time::Duration;

/// (distance, p, shots per batch): batches of roughly 10 to 100 ms.
const CONFIGS: [(usize, &str, usize); 7] = [
    (5, "0.001", 10_000),
    (9, "0.001", 10_000),
    (13, "0.001", 5_000),
    (17, "0.001", 2_000),
    (21, "0.001", 2_000),
    (9, "0.01", 1_000),
    (21, "0.005", 200),
];

fn load(d: usize, p: &str) -> Dem {
    let path = format!(
        "{}/benches/data/surface_d{d}_p{p}.dem.gz",
        env!("CARGO_MANIFEST_DIR")
    );
    let mut text = String::new();
    GzDecoder::new(std::fs::File::open(&path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text.parse().unwrap()
}

/// Samples the model: each error fires with its probability and flips its detectors and
/// observables. Returns the fired detectors of each shot, ascending.
fn sample(dem: &Dem, shots: usize, seed: u64) -> Vec<Vec<usize>> {
    fn walk(dem: &Dem, shift: &mut u64, flips: &mut Vec<u8>, rng: &mut StdRng) {
        for inst in &dem.instructions {
            match inst {
                DemInstruction::Error {
                    probability,
                    targets,
                    ..
                } => {
                    if rng.r#gen::<f64>() < *probability {
                        for &t in targets {
                            if t != SEPARATOR && t & OBSERVABLE_BIT == 0 {
                                let k = (t + *shift) as usize;
                                if k >= flips.len() {
                                    flips.resize(k + 1, 0);
                                }
                                flips[k] ^= 1;
                            }
                        }
                    }
                }
                DemInstruction::ShiftDetectors { shift: s, .. } => *shift += s,
                DemInstruction::Repeat { count, body, .. } => {
                    for _ in 0..*count {
                        walk(body, shift, flips, rng);
                    }
                }
                _ => {}
            }
        }
    }
    let mut rng = StdRng::seed_from_u64(seed);
    (0..shots)
        .map(|_| {
            let mut flips = Vec::new();
            walk(dem, &mut 0, &mut flips, &mut rng);
            (0..flips.len()).filter(|&k| flips[k] == 1).collect()
        })
        .collect()
}

fn bench(c: &mut Criterion) {
    let mut g = c.benchmark_group("decode");
    g.sample_size(10)
        .warm_up_time(Duration::from_secs(1))
        .measurement_time(Duration::from_secs(3));
    for (d, p, shots) in CONFIGS {
        let dem = load(d, p);
        let syndromes = sample(&dem, shots, 2026);
        let id = format!("d{d}_p{p}");
        g.throughput(Throughput::Elements(shots as u64));
        let mut m = Matching::from_dem(&dem).unwrap();
        g.bench_function(BenchmarkId::new("plain", &id), |b| {
            b.iter(|| {
                syndromes
                    .iter()
                    .map(|s| m.decode(s).unwrap())
                    .fold(0, |a, x| a ^ x)
            })
        });
        let mut m = Matching::from_dem_with_correlations(&dem).unwrap();
        g.bench_function(BenchmarkId::new("correlated", &id), |b| {
            b.iter(|| {
                syndromes
                    .iter()
                    .map(|s| m.decode_correlated(s).unwrap())
                    .fold(0, |a, x| a ^ x)
            })
        });
    }
    g.finish();

    // Building the decoder from a model, `repeat` blocks included.
    let mut g = c.benchmark_group("load");
    g.sample_size(10);
    for (d, p) in [(5, "0.001"), (21, "0.001")] {
        let dem = load(d, p);
        g.bench_function(format!("d{d}_p{p}"), |b| {
            b.iter(|| {
                let mut m = Matching::from_dem(&dem).unwrap();
                m.decode(&[]).unwrap() // the decoder is built on the first decode
            })
        });
    }
    g.finish();
}

criterion_group!(benches, bench);
criterion_main!(benches);
