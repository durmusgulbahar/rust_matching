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
