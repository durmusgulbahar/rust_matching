//! Correlated matching and decoding to edges.
//!
//! - Against PyMatching 2.4 (`tests/data/correlated.json` from
//!   `gen_correlated_fixtures.py`): two-pass correlated predictions and weights (exact
//!   doubles), solution edges with and without correlations in PyMatching's order, and
//!   the refusals of DEMs correlated matching cannot use. QEC circuits, hand-written
//!   and random decomposed DEMs.
//! - Independent checks: the edges of a solution explain the syndrome and add up to the
//!   solution's weight; correlations only ever lower weights, and a graph without
//!   correlated errors decodes the same with and without them.
//! - The reweighting strength: with a low one, a distance 3 code corrects every single
//!   fault again (arXiv:2610.26785); weights follow the formula.

use rust_matching::dem::{OBSERVABLE_BIT, SEPARATOR};
use rust_matching::{Dem, DemInstruction, Matching};
use serde::Deserialize;

type Encoded = (String, Vec<f64>, Vec<u64>, String);

#[derive(Deserialize)]
struct Shot {
    events: Vec<usize>,
    error: Option<String>,
    edges: Option<Vec<(i64, i64)>>,
    correlated: Option<(u64, f64)>,
    correlated_edges: Option<Vec<(i64, i64)>>,
    plain: Option<u64>,
}

#[derive(Deserialize)]
struct Case {
    name: String,
    correlations: bool,
    instructions: Vec<Encoded>,
    build_error: Option<String>,
    shots: Option<Vec<Shot>>,
}

#[derive(Deserialize)]
struct Fixture {
    cases: Vec<Case>,
}

fn load() -> Fixture {
    let path = format!("{}/tests/data/correlated.json", env!("CARGO_MANIFEST_DIR"));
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

fn encode(edges: &[(usize, Option<usize>)]) -> Vec<(i64, i64)> {
    edges
        .iter()
        .map(|&(u, v)| (u as i64, v.map_or(-1, |v| v as i64)))
        .collect()
}

#[test]
fn correlated_decoding_matches_pymatching_exactly() {
    let fixture = load();
    let (mut shots, mut changed, mut refused, mut failed) = (0, 0, 0, 0);
    for case in &fixture.cases {
        let dem = to_dem(&case.instructions);
        let built = if case.correlations {
            Matching::from_dem_with_correlations(&dem)
        } else {
            Matching::from_dem(&dem)
        };
        let mut m = match (built, &case.build_error) {
            (Err(e), Some(expected)) => {
                assert_eq!(&e.to_string(), expected, "{}", case.name);
                refused += 1;
                continue;
            }
            (Ok(m), None) => m,
            (Err(e), None) => panic!("{}: Rusq refused: {e}", case.name),
            (Ok(_), Some(e)) => panic!("{}: PyMatching refused, Rusq did not: {e}", case.name),
        };
        assert_eq!(m.has_correlations(), case.correlations);
        for shot in case.shots.as_ref().unwrap() {
            let ctx = format!("{} events {:?}", case.name, shot.events);
            shots += 1;
            if let Some(expected) = &shot.error {
                let e = m.decode_to_edges(&shot.events).unwrap_err();
                assert_eq!(&e.to_string(), expected, "{ctx}");
                if case.correlations {
                    assert_eq!(
                        &m.decode_correlated(&shot.events).unwrap_err().to_string(),
                        expected,
                        "{ctx}"
                    );
                }
                failed += 1;
                continue;
            }
            let edges = m.decode_to_edges(&shot.events).unwrap();
            assert_eq!(
                &encode(&edges),
                shot.edges.as_ref().unwrap(),
                "{ctx}: edges"
            );
            if !case.correlations {
                assert!(m.decode_correlated(&shot.events).is_err(), "{ctx}");
                continue;
            }
            let (obs, weight) = m.decode_correlated_with_weight(&shot.events).unwrap();
            let (pm_obs, pm_weight) = shot.correlated.unwrap();
            assert_eq!(obs, pm_obs, "{ctx}: correlated prediction");
            assert_eq!(
                weight.to_bits(),
                pm_weight.to_bits(),
                "{ctx}: correlated weight"
            );
            let edges = m.decode_to_edges_correlated(&shot.events).unwrap();
            assert_eq!(
                &encode(&edges),
                shot.correlated_edges.as_ref().unwrap(),
                "{ctx}: correlated edges"
            );
            let plain = m.decode(&shot.events).unwrap();
            assert_eq!(plain, shot.plain.unwrap(), "{ctx}: plain prediction");
            assert_eq!(m.decode_correlated(&shot.events).unwrap(), obs);
            changed += (plain != obs) as usize;
        }
    }
    println!(
        "{shots} shots, {changed} changed by correlations, {refused} refused, {failed} failed"
    );
    assert!(shots > 13_000 && changed > 1000 && refused == 5 && failed > 50);
}

/// Detectors flipped and observables crossed by a set of edges, and their total weight,
/// from the graph's own edge table.
fn explain(m: &Matching, edges: &[(usize, Option<usize>)]) -> (Vec<usize>, u64, f64) {
    let mut flips = std::collections::BTreeSet::new();
    let (mut obs, mut weight) = (0u64, 0.0);
    for &(u, v) in edges {
        let e = m.edge(u, v).expect("solution edge exists");
        let (w, o) = (e.weight, e.observables);
        weight += w;
        obs ^= o.iter().fold(0, |acc, &k| acc ^ (1u64 << k));
        for n in [Some(u), v].into_iter().flatten() {
            if !flips.remove(&n) {
                flips.insert(n);
            }
        }
    }
    (flips.into_iter().collect(), obs, weight)
}

#[test]
fn solution_edges_explain_the_syndrome_and_carry_the_weight() {
    let fixture = load();
    let mut checked = 0;
    for case in fixture.cases.iter().filter(|c| c.build_error.is_none()) {
        let dem = to_dem(&case.instructions);
        let mut m = Matching::from_dem(&dem).unwrap();
        for shot in case
            .shots
            .as_ref()
            .unwrap()
            .iter()
            .filter(|s| s.error.is_none())
        {
            let edges = m.decode_to_edges(&shot.events).unwrap();
            let (flips, obs, weight) = explain(&m, &edges);
            let mut events = shot.events.clone();
            events.sort();
            assert_eq!(flips, events, "{}", case.name);
            // The search may take another path of the same weight than the flooder did,
            // crossing other observables (PyMatching does the same): only weights agree.
            let _ = obs;
            let (_, w) = m.decode_with_weight(&shot.events).unwrap();
            // Edge weights are discretized for matching: equal up to rounding.
            assert!(
                (weight - w).abs() <= 1e-4 * (1.0 + w.abs()),
                "{}: {weight} vs {w}",
                case.name
            );
            checked += 1;
        }
    }
    assert!(checked > 12_000);
}

fn err(p: f64, targets: &[u64]) -> DemInstruction {
    DemInstruction::Error {
        probability: p,
        targets: targets.to_vec(),
        tag: String::new(),
    }
}

#[test]
fn correlations_lower_weights_and_need_correlated_errors() {
    // No error has two parts: nothing is correlated, both passes are the same matching.
    let plain = Dem {
        instructions: vec![
            err(0.1, &[0]),
            err(0.1, &[0, 1]),
            err(0.2, &[1, 2 | OBSERVABLE_BIT]),
            err(0.05, &[2]),
            err(0.1, &[1, 2]),
        ],
    };
    let mut a = Matching::from_dem_with_correlations(&plain).unwrap();
    let mut b = Matching::from_dem(&plain).unwrap();
    for events in [vec![], vec![0], vec![1], vec![0, 2], vec![0, 1, 2]] {
        assert_eq!(
            a.decode_correlated_with_weight(&events).unwrap(),
            b.decode_with_weight(&events).unwrap()
        );
    }
    assert!(
        b.decode_correlated(&[0])
            .unwrap_err()
            .to_string()
            .contains("enable_correlations=True")
    );

    // Correlations only lower weights, and decoding puts them back.
    let fixture = load();
    let mut lower = 0;
    for case in fixture
        .cases
        .iter()
        .filter(|c| c.correlations && c.build_error.is_none())
    {
        let mut m = Matching::from_dem_with_correlations(&to_dem(&case.instructions)).unwrap();
        for shot in case
            .shots
            .as_ref()
            .unwrap()
            .iter()
            .filter(|s| s.error.is_none())
        {
            let before = m.decode_with_weight(&shot.events).unwrap();
            let (_, w) = m.decode_correlated_with_weight(&shot.events).unwrap();
            assert!(w <= before.1, "{}", case.name);
            lower += (w < before.1) as usize;
            assert_eq!(m.decode_with_weight(&shot.events).unwrap(), before);
        }
    }
    println!("{lower} shots with a lower correlated weight");
    assert!(lower > 4000);
    // A graph built edge by edge has no correlations: both passes agree.
    let mut g = Matching::new();
    g.add_boundary_edge(0, &[0], 1.0, None, rust_matching::MergeStrategy::Disallow)
        .unwrap();
    g.add_edge(0, 1, &[], 2.0, None, rust_matching::MergeStrategy::Disallow)
        .unwrap();
    assert_eq!(g.decode_correlated_with_weight(&[1]).unwrap(), (1, 3.0));
    // PyMatching: decode_to_edges_array([0, 1]) == [[0, 1], [0, -1]]
    assert_eq!(
        g.decode_to_edges(&[1]).unwrap(),
        vec![(0, Some(1)), (0, None)]
    );
}

/// Every single error of a distance 3 surface code memory (Stim, circuit-level noise 0.001,
/// `decompose_errors=True`): how many are decoded wrongly.
fn wrong_single_faults(dem: &Dem, decode: &mut dyn FnMut(&[usize]) -> u64) -> usize {
    let mut wrong = 0;
    for instruction in &dem.instructions {
        let DemInstruction::Error { targets, .. } = instruction else {
            continue;
        };
        let (mut events, mut observables) = (std::collections::BTreeSet::new(), 0);
        for &t in targets.iter().filter(|&&t| t != SEPARATOR) {
            if t & OBSERVABLE_BIT != 0 {
                observables ^= 1 << (t & !OBSERVABLE_BIT);
            } else if !events.remove(&(t as usize)) {
                events.insert(t as usize);
            }
        }
        let events: Vec<usize> = events.into_iter().collect();
        wrong += usize::from(decode(&events) != observables);
    }
    wrong
}

#[test]
fn a_low_reweighting_strength_restores_the_distance() {
    let dem: Dem = include_str!("data/surface_d3.dem").parse().unwrap();
    let mut m = Matching::from_dem_with_correlations(&dem).unwrap();
    assert_eq!(
        wrong_single_faults(&dem, &mut |e| m.decode(e).unwrap()),
        0,
        "plain matching"
    );
    // The standard rule fails on 6 of the 286, as PyMatching 2.4 does. The other counts are
    // those of PyMatching's pull request 188.
    for (strength, want) in [(1.0, 6), (0.5, 2), (0.2, 0), (0.1, 0), (0.05, 0), (1.0, 6)] {
        m.set_reweighting_strength(strength).unwrap();
        let wrong = wrong_single_faults(&dem, &mut |e| m.decode_correlated(e).unwrap());
        assert_eq!(wrong, want, "strength {strength}");
    }
}

#[test]
fn the_reweighting_strength_scales_the_probability() {
    // Edges 0-1 and 2-3 have probability 0.2 each, and 0.08 / 0.2 = 0.4 given the other.
    let dem = Dem {
        instructions: vec![
            err(1.0 / 7.0, &[0, 1]),
            err(1.0 / 7.0, &[2, 3]),
            err(0.08, &[0, 1, SEPARATOR, 2, 3]),
        ],
    };
    let mut m = Matching::from_dem_with_correlations(&dem).unwrap();
    let all = [0, 1, 2, 3];
    assert_eq!(m.reweighting_strength(), 1.0);
    let default = m.decode_correlated_with_weight(&all).unwrap();
    let plain = m.decode_with_weight(&all).unwrap();
    // Above 1.25 the probability is capped at 0.5; below 0.5 the edge's own probability,
    // 0.2, is higher and stays.
    for strength in [
        2.0,
        1.25,
        1.0,
        0.8,
        0.5,
        0.3,
        1e-9,
        1e-300,
        f64::MIN_POSITIVE,
    ] {
        m.set_reweighting_strength(strength).unwrap();
        let q = (0.4 * strength).clamp(0.2, 0.5);
        let (_, w) = m.decode_correlated_with_weight(&all).unwrap();
        let want = 2.0 * ((1.0 - q) / q).ln();
        assert!((w - want).abs() < 1e-5, "{strength}: {w}, not {want}");
        assert_eq!(m.decode_with_weight(&all).unwrap(), plain);
        assert_eq!(m.clone().decode_correlated_with_weight(&all).unwrap().1, w);
    }
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = m.set_reweighting_strength(bad).unwrap_err().to_string();
        assert!(e.contains("positive"), "{e}");
    }
    m.set_reweighting_strength(1.0).unwrap();
    assert_eq!(m.decode_correlated_with_weight(&all).unwrap(), default);

    // Given the other, each edge has probability 0.09 / 0.0982, above 0.5: the strength
    // applies before the cap.
    let dem = Dem {
        instructions: vec![
            err(0.01, &[0, 1]),
            err(0.01, &[2, 3]),
            err(0.09, &[0, 1, SEPARATOR, 2, 3]),
        ],
    };
    let mut m = Matching::from_dem_with_correlations(&dem).unwrap();
    for (strength, q) in [(1.0, 0.5f64), (0.5, 0.045 / 0.0982), (0.2, 0.018 / 0.0982)] {
        m.set_reweighting_strength(strength).unwrap();
        let (_, w) = m.decode_correlated_with_weight(&all).unwrap();
        let want = 2.0 * ((1.0 - q) / q).ln();
        assert!((w - want).abs() < 1e-5, "{strength}: {w}, not {want}");
    }
}

/// PyMatching issue 196: merging parallel errors just below probability 0.5 can round
/// their weight to a tiny negative number, and the model was refused. All these are valid.
#[test]
fn weights_rounded_below_zero_are_not_refused() {
    let half = 0.499999999999;
    let mut errors = vec![
        err(0.1, &[0, 1, OBSERVABLE_BIT]),
        err(0.01, &[0, 1, OBSERVABLE_BIT, SEPARATOR, 2, 3]),
        err(half, &[2, 3]),
        err(half, &[2, 3]),
    ];
    let model = |instructions: &[DemInstruction]| Dem {
        instructions: instructions.to_vec(),
    };
    let mut plain = Matching::from_dem(&model(&errors)).unwrap();
    assert!(plain.edge(2, Some(3)).unwrap().weight < 0.0, "no rounding");
    let mut a = Matching::from_dem_with_correlations(&model(&errors)).unwrap();
    assert_eq!(a.edge(2, Some(3)).unwrap().weight, 0.0);
    errors.rotate_left(2);
    let mut b = Matching::from_dem_with_correlations(&model(&errors)).unwrap();
    for shot in 0..16usize {
        let events: Vec<usize> = (0..4).filter(|d| shot >> d & 1 == 1).collect();
        let (x, y) = (
            a.decode_correlated_with_weight(&events),
            b.decode_correlated_with_weight(&events),
        );
        assert_eq!(x, y, "{events:?}");
        assert_eq!(x.is_ok(), [0, 3, 12, 15].contains(&shot), "{events:?}");
        assert_eq!(a.decode(&events), plain.decode(&events), "{events:?}");
    }
    // PyMatching takes the model if no rule meets the edge, or only rules that make its
    // weight 0 (given D0 D1, probability 1 here): the weight is left as it is.
    for errors in [
        [err(0.01, &[0, 1, SEPARATOR, 4]), err(0.01, &[2, 3])],
        [err(0.2, &[0, 1, SEPARATOR, 2, 3]), err(0.2, &[4])],
    ] {
        let errors = [&errors[..], &[err(half, &[2, 3]), err(half, &[2, 3])]].concat();
        let mut m = Matching::from_dem_with_correlations(&model(&errors)).unwrap();
        assert!(m.edge(2, Some(3)).unwrap().weight < 0.0);
        assert!(m.decode_correlated(&[0, 1, 2, 3]).is_ok());
    }

    // Forty errors near probability 0.4 between the same detectors.
    let mut refused_before = 0;
    for seed in 0..50u64 {
        let mut errors = vec![err(0.1, &[0, 1]), err(0.01, &[0, 1, SEPARATOR, 2, 3])];
        errors.extend((0..40).map(|i| {
            let x = (seed * 40 + i).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 40;
            err(0.32 + 0.08 * x as f64 / (1 << 24) as f64, &[2, 3])
        }));
        let dem = model(&errors);
        let w = Matching::from_dem(&dem)
            .unwrap()
            .edge(2, Some(3))
            .unwrap()
            .weight;
        refused_before += usize::from(w < 0.0);
        let mut m = Matching::from_dem_with_correlations(&dem).unwrap();
        assert_eq!(m.edge(2, Some(3)).unwrap().weight, w.max(0.0));
        assert!(m.decode_correlated(&[0, 1, 2, 3]).is_ok());
    }
    assert!(refused_before > 0, "the case is not reached");
}
