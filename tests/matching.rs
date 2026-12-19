//! Matching decoder tests.
//!
//! - Against PyMatching 2.4, prediction for prediction and weight for weight (exact
//!   doubles): `tests/data/matching.json` from `gen_matching_fixtures.py`. QEC circuits
//!   (Stim samples), hand-written and random DEMs, random graphs built edge by edge.
//! - Against an exact oracle, with no PyMatching involved: on small graphs every edge
//!   subset is enumerated, giving the minimum weight of a correction for every syndrome
//!   and the observables such corrections flip.

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rust_matching::{Dem, DemInstruction, MAX_EDGE_WEIGHT, Matching, MergeStrategy};
use serde::Deserialize;
use serde_json::Value;

/// [type, args, targets, tag], as written by the generator.
type Encoded = (String, Vec<f64>, Vec<u64>, String);

#[derive(Deserialize)]
struct QecCase {
    name: String,
    num_detectors: usize,
    num_observables: usize,
    instructions: Vec<Encoded>,
    /// The error probabilities PyMatching decoded with: Stim's, rounded to 16 digits.
    pymatching_probabilities: Vec<f64>,
    /// [events, actual observables, predicted observables, weight]
    shots: Vec<(Vec<usize>, u64, u64, f64)>,
}

#[derive(Deserialize)]
struct DemCase {
    name: String,
    num_detectors: usize,
    num_observables: usize,
    instructions: Vec<Encoded>,
    build_error: Option<String>,
    shots: Vec<Shot>,
}

#[derive(Deserialize)]
struct Op {
    kind: String,
    u: usize,
    v: usize,
    weight: f64,
    observables: Vec<usize>,
    probability: f64,
    strategy: String,
    error: Option<String>,
}

#[derive(Deserialize)]
struct GraphCase {
    name: String,
    ops: Vec<Op>,
    boundary_nodes: Vec<usize>,
    num_nodes: usize,
    num_observables: usize,
    shots: Vec<Shot>,
}

/// [events, predicted observables or null, weight or error message]
type Shot = (Vec<usize>, Option<u64>, Value);

#[derive(Deserialize)]
struct Fixture {
    qec: Vec<QecCase>,
    dems: Vec<DemCase>,
    graphs: Vec<GraphCase>,
}

fn load() -> Fixture {
    let path = format!("{}/tests/data/matching.json", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn to_dem(instructions: &[Encoded]) -> Dem {
    let instructions = instructions
        .iter()
        .map(|(kind, args, targets, tag)| match kind.as_str() {
            "error" => DemInstruction::Error {
                probability: args[0],
                targets: targets.clone(),
                tag: tag.clone(),
            },
            "detector" => DemInstruction::Detector {
                coords: args.clone(),
                target: targets[0],
                tag: tag.clone(),
            },
            "logical_observable" => DemInstruction::LogicalObservable {
                target: targets[0],
                tag: tag.clone(),
            },
            "shift_detectors" => DemInstruction::ShiftDetectors {
                coords: args.clone(),
                shift: targets[0],
                tag: tag.clone(),
            },
            other => panic!("unexpected DEM instruction {other}"),
        })
        .collect();
    Dem { instructions }
}

/// Checks one decoded shot against PyMatching's; returns a description on mismatch.
///
/// PyMatching only reports its first `pm_observables` observables (see
/// `graph_shots_match_pymatching_exactly`); `dropped` counts shots where Rusq predicts
/// a flip of a later one.
fn check_shot(
    m: &mut Matching,
    shot: &Shot,
    pm_observables: usize,
    dropped: &mut usize,
) -> Result<(), String> {
    let (events, predicted, weight) = shot;
    match (m.decode_with_weight(events), predicted) {
        (Ok((obs, w)), Some(p)) => {
            let expected = weight.as_f64().unwrap();
            let seen = if pm_observables >= 64 {
                u64::MAX
            } else {
                (1 << pm_observables) - 1
            };
            *dropped += (obs & !seen != 0) as usize;
            if obs & seen != *p || w.to_bits() != expected.to_bits() {
                return Err(format!(
                    "events {events:?}: got ({obs}, {w:?}), PyMatching ({p}, {expected:?})"
                ));
            }
        }
        (Err(e), None) => {
            let expected = weight.as_str().unwrap();
            if !(e.to_string().contains("No perfect matching")
                && expected.contains("No perfect matching"))
            {
                return Err(format!(
                    "events {events:?}: error {e:?}, PyMatching {expected:?}"
                ));
            }
        }
        (got, _) => {
            return Err(format!(
                "events {events:?}: got {got:?}, PyMatching {predicted:?} {weight}"
            ));
        }
    }
    Ok(())
}

#[test]
fn qec_shots_match_pymatching_exactly() {
    let fixture = load();
    let mut shots = 0;
    for case in &fixture.qec {
        let dem = to_dem(&case.instructions);

        // PyMatching reads the DEM through Stim's 16-digit text: decode with its probabilities.
        let mut rounded = dem.clone();
        let mut probabilities = case.pymatching_probabilities.iter();
        for inst in &mut rounded.instructions {
            if let DemInstruction::Error { probability, .. } = inst {
                *probability = *probabilities.next().unwrap();
            }
        }
        assert!(probabilities.next().is_none());
        let mut m = Matching::from_dem(&rounded).unwrap();
        assert_eq!(m.num_detectors(), case.num_detectors, "{}", case.name);
        assert_eq!(m.num_observables(), case.num_observables, "{}", case.name);
        assert_eq!(m.ignored_hyperedges(), 0, "{}", case.name);
        for (events, _, predicted, weight) in &case.shots {
            let (obs, w) = m.decode_with_weight(events).unwrap();
            assert_eq!(
                (obs, w.to_bits()),
                (*predicted, weight.to_bits()),
                "{}: events {events:?}: got ({obs}, {w}), PyMatching ({predicted}, {weight})",
                case.name
            );
            shots += 1;
        }
        // The same shots bit-packed, decoded as a batch, with junk in the padding bits.
        let stride = case.num_detectors.div_ceil(8);
        let mut packed = vec![0u8; case.shots.len() * stride];
        for (j, (events, ..)) in case.shots.iter().enumerate() {
            for &d in events {
                packed[j * stride + d / 8] |= 1 << (d % 8);
            }
            if !case.num_detectors.is_multiple_of(8) {
                packed[j * stride + stride - 1] |= 0xff << (case.num_detectors % 8);
            }
        }
        let out = m.decode_batch(&packed, case.num_detectors).unwrap();
        let out_stride = case.num_observables.div_ceil(8);
        assert_eq!(out.len(), case.shots.len() * out_stride, "{}", case.name);
        for (j, (.., predicted, _)) in case.shots.iter().enumerate() {
            let mut bytes = [0u8; 8];
            bytes[..out_stride].copy_from_slice(&out[j * out_stride..(j + 1) * out_stride]);
            assert_eq!(
                u64::from_le_bytes(bytes),
                *predicted,
                "{}: batch shot {j}",
                case.name
            );
        }
    }
    assert_eq!(shots, 8100);
}

#[test]
fn dem_shots_match_pymatching_exactly() {
    let fixture = load();
    let (mut shots, mut errors) = (0, 0);
    for case in &fixture.dems {
        let built = Matching::from_dem(&to_dem(&case.instructions));
        assert!(case.build_error.is_none(), "{}", case.name);
        let mut m = built.unwrap();
        assert_eq!(m.num_detectors(), case.num_detectors, "{}", case.name);
        assert_eq!(m.num_observables(), case.num_observables, "{}", case.name);
        let mut dropped = 0;
        for shot in &case.shots {
            if let Err(e) = check_shot(&mut m, shot, case.num_observables, &mut dropped) {
                panic!("{}: {e}", case.name);
            }
            shots += 1;
            errors += shot.1.is_none() as usize;
        }
        assert_eq!(dropped, 0, "{}", case.name);
    }
    assert_eq!((shots, errors), (3040, 92));
}

fn strategy(name: &str) -> MergeStrategy {
    match name {
        "disallow" => MergeStrategy::Disallow,
        "independent" => MergeStrategy::Independent,
        "smallest-weight" => MergeStrategy::SmallestWeight,
        "keep-original" => MergeStrategy::KeepOriginal,
        "replace" => MergeStrategy::Replace,
        other => panic!("unknown strategy {other}"),
    }
}

#[test]
fn graph_shots_match_pymatching_exactly() {
    let fixture = load();
    let (mut shots, mut refused, mut uncounted, mut dropped) = (0, 0, 0, 0);
    for case in &fixture.graphs {
        let mut m = Matching::new();
        for op in &case.ops {
            // PyMatching marks an unknown probability with -1.
            let p = Some(op.probability).filter(|&p| p >= 0.0);
            let s = strategy(&op.strategy);
            let r = if op.kind == "boundary" {
                m.add_boundary_edge(op.u, &op.observables, op.weight, p, s)
            } else {
                m.add_edge(op.u, op.v, &op.observables, op.weight, p, s)
            };
            if op.weight.abs() > MAX_EDGE_WEIGHT {
                assert!(r.is_err(), "{}: heavy edge accepted", case.name);
                refused += 1;
            } else if let Some(e) = &op.error {
                let ours = r.expect_err(&case.name);
                assert!(
                    e.contains("already exists") && ours.to_string().contains("already exists")
                );
                refused += 1;
            } else {
                r.unwrap();
            }
        }
        if !case.boundary_nodes.is_empty() {
            m.set_boundary_nodes(&case.boundary_nodes);
        }
        assert_eq!(m.num_nodes(), case.num_nodes, "{}", case.name);
        // PyMatching does not count observables that a merge brings in (replace,
        // smallest-weight), and leaves them out of its predictions; Rusq counts them.
        assert!(m.num_observables() >= case.num_observables, "{}", case.name);
        uncounted += (m.num_observables() > case.num_observables) as usize;
        for shot in &case.shots {
            if let Err(e) = check_shot(&mut m, shot, case.num_observables, &mut dropped) {
                panic!("{}: {e}", case.name);
            }
            shots += 1;
        }
    }
    assert_eq!(shots, 7500);
    assert!(refused > 30, "only {refused} refused edges");
    println!(
        "{uncounted} graphs where PyMatching undercounts observables; {dropped} shots where it drops a flip"
    );
    assert!(dropped > 0 && uncounted > 0);
}

/// Minimum weight over all edge subsets with the given syndrome, and the set of
/// observable masks (bit `o` = mask `o`) reached at that weight.
fn brute_force(
    n: usize,
    edges: &[(usize, Option<usize>, i64, u64)],
    boundary_mask: u32,
) -> Vec<Option<(i64, u8)>> {
    let mut best: Vec<Option<(i64, u8)>> = vec![None; 1 << n];
    let (mut syn, mut weight, mut obs) = (0u32, 0i64, 0u64);
    let mut update = |syn: u32, weight: i64, obs: u64| {
        let slot = &mut best[syn as usize];
        match slot {
            Some((w, set)) if *w == weight => *set |= 1 << obs,
            Some((w, _)) if *w < weight => {}
            _ => *slot = Some((weight, 1 << obs)),
        }
    };
    update(0, 0, 0);
    let mut in_set = vec![false; edges.len()];
    for i in 1u32..(1 << edges.len()) {
        let k = i.trailing_zeros() as usize;
        let (u, v, w, o) = edges[k];
        in_set[k] = !in_set[k];
        let sign = if in_set[k] { 1 } else { -1 };
        syn ^= 1 << u;
        if let Some(v) = v {
            syn ^= 1 << v;
        }
        weight += sign * w;
        obs ^= o;
        update(syn & !boundary_mask, weight, obs);
    }
    best
}

#[test]
fn matches_exact_minimum_weight_on_small_graphs() {
    let mut rng = StdRng::seed_from_u64(55);
    let (mut checked, mut unmatchable, mut negative) = (0, 0, 0);
    for case in 0..300 {
        let n = rng.gen_range(2..=8);
        let boundary: Vec<usize> = if rng.gen_bool(0.3) {
            (0..rng.gen_range(1..=2))
                .map(|_| rng.gen_range(0..n))
                .collect()
        } else {
            vec![]
        };
        let boundary_mask = boundary.iter().fold(0u32, |m, &b| m | 1 << b);
        let mut m = Matching::new();
        let mut edges = Vec::new();
        let mut used = std::collections::HashSet::new();
        for _ in 0..rng.gen_range(1..=13) {
            let u = rng.gen_range(0..n);
            let v = if rng.gen_bool(0.25) {
                None
            } else {
                Some((u + rng.gen_range(1..n)) % n)
            };
            let key = v.map_or((u, usize::MAX), |v| (u.min(v), u.max(v)));
            if !used.insert(key) {
                continue;
            }
            // PyMatching keeps one edge per node to the boundary, and drops edges between
            // boundary nodes: both are only optimal for non-negative weights there.
            let touches_boundary =
                v.is_none_or(|v| boundary_mask >> v & 1 == 1) || boundary_mask >> u & 1 == 1;
            let w: i64 = if touches_boundary {
                rng.gen_range(0..=9)
            } else {
                rng.gen_range(-3..=9)
            };
            negative += (w < 0) as usize;
            let o: u64 = rng.gen_range(0..8);
            let obs: Vec<usize> = (0..3).filter(|b| o >> b & 1 == 1).collect();
            match v {
                Some(v) => m.add_edge(u, v, &obs, w as f64, None, MergeStrategy::Disallow),
                None => m.add_boundary_edge(u, &obs, w as f64, None, MergeStrategy::Disallow),
            }
            .unwrap();
            edges.push((u, v, w, o));
        }
        if !boundary.is_empty() {
            m.set_boundary_nodes(&boundary);
        }
        let n = m.num_nodes().max(n);
        let best = brute_force(n, &edges, boundary_mask);
        for syndrome in 0u32..(1 << n) {
            let events: Vec<usize> = (0..n).filter(|&d| syndrome >> d & 1 == 1).collect();
            let got = m.decode_with_weight(&events);
            match best[(syndrome & !boundary_mask) as usize] {
                None => {
                    assert!(
                        got.is_err(),
                        "case {case}: {events:?} decoded but has no correction"
                    );
                    unmatchable += 1;
                }
                Some((w, set)) => {
                    let (obs, weight) =
                        got.unwrap_or_else(|e| panic!("case {case}: {events:?}: {e}"));
                    assert_eq!(weight, w as f64, "case {case}: {events:?} {edges:?}");
                    assert!(
                        set >> obs & 1 == 1,
                        "case {case}: {events:?}: observables {obs} not reached at weight {w}"
                    );
                }
            }
            checked += 1;
        }
    }
    assert!(checked > 10_000 && unmatchable > 1000 && negative > 100);
}
