//! Graphs as bytes: a graph read back is the same graph and decodes the same, and bytes that
//! were cut short or changed never panic.

use rust_matching::MergeStrategy::{Independent, SmallestWeight};
use rust_matching::{Dem, Matching};

fn correlated() -> Matching {
    let dem: Dem = include_str!("data/surface_d3.dem").parse().unwrap();
    let mut m = Matching::from_dem_with_correlations(&dem).unwrap();
    m.set_reweighting_strength(0.3).unwrap();
    m
}

/// Every kind of edge: negative, without a probability, on boundary nodes, a self-loop, more
/// than 64 observables, unused nodes and observables.
fn built_by_hand() -> Matching {
    let mut m = Matching::new();
    m.add_edge(0, 1, &[0, 70], 1.5, Some(0.2), SmallestWeight)
        .unwrap();
    m.add_edge(2, 1, &[3], -0.5, None, SmallestWeight).unwrap();
    m.add_edge(1, 2, &[], 0.7, Some(0.1), Independent).unwrap();
    m.add_edge(2, 3, &[1], 2.0, None, SmallestWeight).unwrap();
    m.add_edge(3, 3, &[2], -1.0, None, SmallestWeight).unwrap();
    m.add_boundary_edge(0, &[5], 0.25, None, SmallestWeight)
        .unwrap();
    m.set_boundary_nodes(&[3]);
    m.ensure_num_nodes(6).unwrap();
    m.ensure_num_observables(90);
    m
}

/// All answers to all sets of events on the first 9 nodes.
fn answers(m: &mut Matching) -> Vec<String> {
    let n = m.num_nodes().min(9);
    let mut out = Vec::new();
    for shot in 0..1usize << n {
        let e: Vec<usize> = (0..n).filter(|d| shot >> d & 1 == 1).collect();
        out.push(format!(
            "{:?} {:?} {:?} {:?} {:?} {:?}",
            m.decode_to_observables_with_weight(&e),
            m.decode_to_edges(&e),
            m.decode_to_matched_pairs(&e),
            m.decode_to_observables_correlated_with_weight(&e),
            m.decode_to_edges_correlated(&e),
            m.decode_to_matched_pairs_correlated(&e),
        ));
    }
    out
}

#[test]
fn a_graph_read_back_is_the_same() {
    let dem: Dem = "error(0.1) D0 D1 D2\nerror(0.1) D0 D1 L2\nerror(0.2) D1"
        .parse()
        .unwrap();
    let plain = Matching::from_dem(&dem).unwrap();
    assert_eq!(plain.ignored_hyperedges(), 1);
    for mut m in [Matching::new(), plain, built_by_hand(), correlated()] {
        let bytes = m.to_bytes();
        let mut copy = Matching::from_bytes(&bytes).unwrap();
        assert_eq!(copy.to_bytes(), bytes);
        assert_eq!(format!("{copy:?}"), format!("{m:?}"));
        assert!(copy.edges().eq(m.edges()));
        assert_eq!(copy.ignored_hyperedges(), m.ignored_hyperedges());
        assert_eq!(copy.reweighting_strength(), m.reweighting_strength());
        assert_eq!(answers(&mut copy), answers(&mut m));
        // Still a graph that can grow: the index of edges is there.
        if m.num_edges() > 0 {
            for g in [&mut m, &mut copy] {
                g.add_edge(0, 1, &[], 0.1, None, Independent).unwrap();
                g.add_edge(1, 2, &[], 0.1, None, Independent).unwrap();
            }
            assert_eq!(copy.num_edges(), m.num_edges());
            assert!(copy.edges().eq(m.edges()));
        }
    }
}

#[test]
fn damaged_bytes_are_errors_or_graphs() {
    assert!(Matching::from_bytes(b"").is_err());
    let mut refused = 0;
    for m in [built_by_hand(), correlated()] {
        let bytes = m.to_bytes();
        for n in 0..bytes.len() {
            assert!(Matching::from_bytes(&bytes[..n]).is_err(), "{n} bytes");
        }
        let mut longer = bytes.clone();
        longer.push(0);
        assert!(Matching::from_bytes(&longer).is_err());
        for i in 0..bytes.len() {
            for change in [0x01, 0x80, 0xff] {
                let mut b = bytes.clone();
                b[i] ^= change;
                match Matching::from_bytes(&b) {
                    Err(e) => {
                        assert!(e.to_string().contains("to_bytes"), "{e}");
                        refused += 1;
                    }
                    // Millions of nodes are valid, and slow to build.
                    Ok(mut m) if m.num_nodes() < 1000 => {
                        let (nodes, observables) = (m.num_nodes(), m.num_observables());
                        assert!(m.edges().all(|(u, v, e)| u < nodes
                            && v.is_none_or(|v| v < nodes)
                            && e.observables.iter().all(|&k| k < observables)));
                        for events in [&[][..], &[0], &[0, 1], &[0, 1, 2]] {
                            let _ = m.decode_to_observables_with_weight(events);
                            let _ = m.decode_to_edges_correlated(events);
                            let _ = m.decode_to_matched_pairs(events);
                        }
                    }
                    Ok(_) => {}
                }
            }
        }
    }
    assert!(refused > 1000, "{refused}");
}
