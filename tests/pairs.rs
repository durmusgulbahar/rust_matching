//! [`Matching::decode_to_matched_pairs`] against what a matching is, without PyMatching:
//! every detection event is matched once, and the shortest paths between the pairs weigh
//! as much as the solution. (Against PyMatching: `fuzz/diff_pymatching.py`.)

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rust_matching::{Matching, MergeStrategy::SmallestWeight};

#[test]
fn pairs_cover_the_events_and_weigh_as_the_solution() {
    let mut rng = StdRng::seed_from_u64(1);
    let (mut matched, mut unmatched) = (0, 0);
    for _ in 0..400 {
        let n = 2 + rng.gen_range(0..20);
        let mut m = Matching::new();
        m.ensure_num_nodes(n).unwrap();
        // All shortest distances; index n is the boundary, not passed through.
        let mut dist = vec![vec![f64::INFINITY; n + 1]; n + 1];
        for _ in 0..rng.gen_range(0..4 * n) {
            let (u, v, w) = (
                rng.gen_range(0..n),
                rng.gen_range(0..n + 1),
                1.0 + rng.gen_range(0..9) as f64,
            );
            if u == v {
                continue;
            }
            if v == n {
                m.add_boundary_edge(u, &[], w, None, SmallestWeight)
                    .unwrap();
            } else {
                m.add_edge(u, v, &[], w, None, SmallestWeight).unwrap();
            }
            dist[u][v] = dist[u][v].min(w);
            dist[v][u] = dist[u][v];
        }
        for k in 0..n {
            for a in 0..=n {
                for b in 0..=n {
                    dist[a][b] = dist[a][b].min(dist[a][k] + dist[k][b]);
                }
            }
        }
        for _ in 0..10 {
            let events: Vec<usize> = (0..n).filter(|_| rng.gen_range(0..3) == 0).collect();
            let solution = m.decode_with_weight(&events);
            let pairs = m.decode_to_matched_pairs(&events);
            let Ok((_, weight)) = solution else {
                assert!(pairs.is_err());
                unmatched += 1;
                continue;
            };
            let pairs = pairs.unwrap();
            let mut covered: Vec<usize> = pairs
                .iter()
                .flat_map(|&(u, v)| [Some(u), v])
                .flatten()
                .collect();
            covered.sort_unstable();
            assert_eq!(covered, events);
            let total: f64 = pairs.iter().map(|&(u, v)| dist[u][v.unwrap_or(n)]).sum();
            assert!((total - weight).abs() < 1e-3, "{total} {weight}");
            // Decoding again, another way, is not disturbed.
            assert_eq!(m.decode_with_weight(&events).unwrap().1, weight);
            matched += 1;
        }
    }
    assert!(matched > 1000 && unmatched > 100, "{matched} {unmatched}");
}

#[test]
fn boundary_nodes_and_negative_weights() {
    let mut m = Matching::new();
    m.add_edge(0, 1, &[], 1.0, None, SmallestWeight).unwrap();
    m.add_edge(1, 2, &[], 1.0, None, SmallestWeight).unwrap();
    m.set_boundary_nodes(&[2]);
    // The boundary node reads as the boundary, and an event on it is ignored.
    assert_eq!(m.decode_to_matched_pairs(&[1, 2]).unwrap(), [(1, None)]);
    assert_eq!(m.decode_to_matched_pairs(&[]).unwrap(), []);
    // Negative weights: refused even on a self-loop, and without events.
    for (u, v) in [(0, 1), (0, 0)] {
        let mut m = Matching::new();
        m.add_edge(0, 1, &[], 1.0, None, SmallestWeight).unwrap();
        m.add_edge(u, v, &[], -1.0, None, SmallestWeight).unwrap();
        for events in [&[][..], &[0, 1]] {
            let e = m.decode_to_matched_pairs(events).unwrap_err();
            assert!(e.to_string().contains("negative weights"), "{e}");
        }
    }
}

#[test]
fn sizes_can_be_raised_but_not_lowered() {
    let mut m = Matching::new();
    m.add_edge(0, 1, &[70], 1.0, None, SmallestWeight).unwrap();
    m.ensure_num_nodes(1).unwrap();
    m.ensure_num_observables(3);
    assert_eq!((m.num_nodes(), m.num_observables()), (2, 71));
    m.ensure_num_nodes(5).unwrap();
    m.ensure_num_observables(100);
    assert_eq!((m.num_nodes(), m.num_observables()), (5, 100));
    let (obs, weight) = m.decode_to_observables_with_weight(&[0, 1]).unwrap();
    assert_eq!((obs, weight), (vec![70], 1.0));
    assert!(m.decode(&[4]).is_err()); // no edge there
    assert!(
        m.ensure_num_nodes(rust_matching::MAX_NODE_INDEX + 2)
            .is_err()
    );
}

#[test]
fn correlated_pairs_are_the_second_pass() {
    use std::collections::{BTreeMap, BTreeSet};
    let dem: rust_matching::Dem = include_str!("data/surface_d3.dem").parse().unwrap();
    let mut m = Matching::from_dem_with_correlations(&dem).unwrap();
    let n = m.num_detectors();
    let mut other_pairs = 0;
    for seed in 1..=2000u64 {
        // About a quarter of the detectors.
        let bits = |k: u64| (seed * 2 + k).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> (64 - n);
        let events: Vec<usize> = (0..n).filter(|d| bits(0) & bits(1) >> d & 1 == 1).collect();
        let pairs = m.decode_to_matched_pairs_correlated(&events).unwrap();
        // Every event once.
        let mut ends: Vec<usize> = pairs
            .iter()
            .flat_map(|&(u, v)| [Some(u), v])
            .flatten()
            .collect();
        ends.sort_unstable();
        assert_eq!(ends, events);
        // The solution's edges link the ends of each pair, or lead to the boundary.
        let mut next: BTreeMap<usize, Vec<Option<usize>>> = BTreeMap::new();
        for (u, v) in m.decode_to_edges_correlated(&events).unwrap() {
            next.entry(u).or_default().push(v);
            if let Some(v) = v {
                next.entry(v).or_default().push(Some(u));
            }
        }
        for &(u, v) in &pairs {
            let (mut seen, mut queue) = (BTreeSet::from([Some(u)]), vec![u]);
            while let Some(x) = queue.pop() {
                for &y in next.get(&x).into_iter().flatten() {
                    if seen.insert(y) {
                        queue.extend(y);
                    }
                }
            }
            assert!(seen.contains(&v), "{events:?}: no path {u} to {v:?}");
        }
        // The weights are put back.
        let plain = m.decode_to_matched_pairs(&events).unwrap();
        assert_eq!(m.clone().decode_to_matched_pairs(&events).unwrap(), plain);
        other_pairs += usize::from(plain != pairs);
    }
    assert!(other_pairs > 100, "{other_pairs}");
    let mut plain = Matching::from_dem(&dem).unwrap();
    let e = plain.decode_to_matched_pairs_correlated(&[0]).unwrap_err();
    assert!(e.to_string().contains("enable_correlations=True"), "{e}");
}
