//! An exact oracle that does not depend on PyMatching, for larger graphs than the edge
//! subset enumeration in `matching.rs` can reach.
//!
//! The decoder finds a minimum-weight set of edges whose endpoints flip exactly the
//! detection events (a minimum T-join, T the events; the boundary absorbs any parity).
//! With positive weights such a set splits into shortest paths that pair up the events,
//! or join one to the boundary, so its weight is that of a minimum-weight perfect
//! matching of the events in the shortest-path metric:
//!
//! - **Floyd–Warshall** over the graph plus one boundary node gives, for every pair, the
//!   shortest distance and the set of observable masks of the shortest paths.
//! - **Dynamic programming over subsets of the events**: the lowest event in a subset is
//!   matched to another event of the subset or to the boundary. It gives the minimum
//!   weight and every observable mask reachable at that weight, for up to about 18 events.
//! - **Negative weights**, as in any minimum T-join: every negative edge is taken first
//!   (its endpoints flip, its weight and observables are added) and then costs |w|.
//!
//! Random non-planar graphs of up to 60 nodes, boundary edges, boundary nodes, negative
//! edges, and syndromes of up to 18 events. Checked: the weight exactly (integral weights
//! decode exactly), the observables among those the oracle reaches at that weight, and a
//! failure exactly when no correction exists.

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rust_matching::{Matching, MergeStrategy};

const INF: i64 = i64::MAX / 4;
/// Observables are 3 bits, so a set of masks is a `u8` (bit `m` = mask `m`).
type Masks = u8;

fn xor_sets(a: Masks, b: Masks) -> Masks {
    let mut out = 0;
    for x in 0..8 {
        if a >> x & 1 == 1 {
            for y in 0..8 {
                if b >> y & 1 == 1 {
                    out |= 1 << (x ^ y);
                }
            }
        }
    }
    out
}

/// A graph as the oracle sees it: node `n` is the boundary.
struct Graph {
    n: usize,
    /// (u, v, weight, observable mask); v == n for the boundary.
    edges: Vec<(usize, usize, i64, u8)>,
}

/// Shortest distances and the observable masks of the shortest paths, all pairs, over
/// positive weights.
fn shortest_paths(n: usize, edges: &[(usize, usize, i64, u8)]) -> Vec<Vec<(i64, Masks)>> {
    let size = n + 1;
    let mut d = vec![vec![(INF, 0u8); size]; size];
    for (i, row) in d.iter_mut().enumerate() {
        row[i] = (0, 1); // the empty path, mask 0
    }
    for &(u, v, w, o) in edges {
        assert!(w > 0);
        for (a, b) in [(u, v), (v, u)] {
            let cell = &mut d[a][b];
            if w < cell.0 {
                *cell = (w, 1 << o);
            } else if w == cell.0 {
                cell.1 |= 1 << o;
            }
        }
    }
    for k in 0..size {
        // Row k does not change in round k (d[k][k] = 0 with positive weights).
        let row_k = d[k].clone();
        for row_i in d.iter_mut() {
            let (dik, sik) = row_i[k];
            if dik >= INF {
                continue;
            }
            for (cell, &(dkj, skj)) in row_i.iter_mut().zip(&row_k) {
                if dkj >= INF {
                    continue;
                }
                let cand = dik + dkj;
                if cand < cell.0 {
                    *cell = (cand, xor_sets(sik, skj));
                } else if cand == cell.0 {
                    cell.1 |= xor_sets(sik, skj);
                }
            }
        }
    }
    d
}

/// Minimum weight and the reachable observable masks of a correction of `events`, or
/// `None` when none exists. `d` is over the absolute weights, `base` the weight and
/// observables of the negative edges taken first.
fn oracle(d: &[Vec<(i64, Masks)>], boundary: usize, events: &[usize]) -> Option<(i64, Masks)> {
    let k = events.len();
    let mut f: Vec<(i64, Masks)> = vec![(INF, 0); 1 << k];
    f[0] = (0, 1);
    for s in 1usize..(1 << k) {
        let i = s.trailing_zeros() as usize;
        let rest = s & !(1 << i);
        let mut best = (INF, 0u8);
        let mut consider = |w: i64, masks: Masks| {
            if w < best.0 {
                best = (w, masks);
            } else if w == best.0 {
                best.1 |= masks;
            }
        };
        // i to the boundary
        let (db, sb) = d[events[i]][boundary];
        if db < INF && f[rest].0 < INF {
            consider(db + f[rest].0, xor_sets(sb, f[rest].1));
        }
        // i to another event j
        let mut r = rest;
        while r != 0 {
            let j = r.trailing_zeros() as usize;
            r &= r - 1;
            let sub = rest & !(1 << j);
            let (dij, sij) = d[events[i]][events[j]];
            if dij < INF && f[sub].0 < INF {
                consider(dij + f[sub].0, xor_sets(sij, f[sub].1));
            }
        }
        f[s] = best;
    }
    let (w, masks) = f[(1 << k) - 1];
    (w < INF).then_some((w, masks))
}

/// A graph, edge by edge as given to the decoder (`None` = the boundary).
type Edges = Vec<(usize, Option<usize>, i64, u8)>;

fn random_case(rng: &mut StdRng) -> (Matching, Graph, Vec<usize>, Edges) {
    let n = rng.gen_range(10..=60);
    let boundary_nodes: Vec<usize> = if rng.gen_bool(0.3) {
        (0..rng.gen_range(1..=3))
            .map(|_| rng.gen_range(0..n))
            .collect()
    } else {
        vec![]
    };
    let is_bnode = |x: usize| boundary_nodes.contains(&x);
    let negative_edges = rng.gen_bool(0.5);
    let mut m = Matching::new();
    let mut edges = Vec::new(); // as given to the decoder: v None = boundary
    let mut used = std::collections::HashSet::new();
    for _ in 0..rng.gen_range(n..=3 * n) {
        let u = rng.gen_range(0..n);
        let v = if rng.gen_bool(0.15) {
            None
        } else {
            Some((u + rng.gen_range(1..n)) % n)
        };
        let key = v.map_or((u, usize::MAX), |v| (u.min(v), u.max(v)));
        if !used.insert(key) {
            continue;
        }
        let touches_boundary = v.is_none_or(is_bnode) || is_bnode(u);
        // Negative weights only away from the boundary (PyMatching keeps one edge per node
        // to the boundary, only optimal for non-negative weights there).
        let w: i64 = if negative_edges && !touches_boundary && rng.gen_bool(0.08) {
            -rng.gen_range(1..=9)
        } else {
            rng.gen_range(1..=9)
        };
        let o: u8 = rng.gen_range(0..8);
        let obs: Vec<usize> = (0..3).filter(|b| o >> b & 1 == 1).collect();
        match v {
            Some(v) => m.add_edge(u, v, &obs, w as f64, None, MergeStrategy::Disallow),
            None => m.add_boundary_edge(u, &obs, w as f64, None, MergeStrategy::Disallow),
        }
        .unwrap();
        edges.push((u, v, w, o));
    }
    if !boundary_nodes.is_empty() {
        m.set_boundary_nodes(&boundary_nodes);
    }
    let n = m.num_nodes();
    // The oracle's graph: boundary nodes and the boundary are one node, `n`. Edges
    // between two boundary nodes, or a boundary node and the boundary, never matter.
    let to_node = |x: Option<usize>| match x {
        None => n,
        Some(x) if is_bnode(x) => n,
        Some(x) => x,
    };
    let oracle_edges: Vec<(usize, usize, i64, u8)> = edges
        .iter()
        .map(|&(u, v, w, o)| (to_node(Some(u)), to_node(v), w, o))
        .filter(|&(u, v, _, _)| u != v)
        .collect();
    (
        m,
        Graph {
            n,
            edges: oracle_edges,
        },
        boundary_nodes,
        edges,
    )
}

/// What a run covered.
#[derive(Debug, Default)]
struct Coverage {
    shots: usize,
    unmatchable: usize,
    largest: usize,
    /// Shots with at least 14 events.
    large: usize,
    /// Shots on graphs with negative edges.
    negative: usize,
    /// Shots on graphs with boundary nodes.
    boundary_nodes: usize,
    /// Shots where several observable masks are optimal.
    degenerate: usize,
}

fn run(seed: u64, cases: usize, max_events: usize) -> Coverage {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut c = Coverage::default();
    for case in 0..cases {
        let (mut m, g, boundary_nodes, edges) = random_case(&mut rng);
        // Negative edges are taken first; the rest of the problem has weights |w|.
        let (mut base_w, mut base_o, mut flips) = (0i64, 0u8, vec![false; g.n + 1]);
        let mut positive = Vec::new();
        for &(u, v, w, o) in &g.edges {
            if w < 0 {
                base_w += w;
                base_o ^= o;
                flips[u] ^= true;
                flips[v] ^= true;
            }
            positive.push((u, v, w.abs(), o));
        }
        let d = shortest_paths(g.n, &positive);
        let real_nodes: Vec<usize> = (0..g.n).filter(|x| !boundary_nodes.contains(x)).collect();
        for shot in 0..24 {
            // Half random sets of nodes, half from flipping random edges (matchable).
            let mut syndrome = vec![false; g.n];
            if shot % 2 == 0 {
                let k = rng.gen_range(0..=max_events);
                for _ in 0..k {
                    let x = rng.gen_range(0..g.n);
                    syndrome[x] ^= true;
                }
            } else {
                let q = rng.gen_range(0.02..0.15);
                for &(u, v, _, _) in &edges {
                    if rng.gen_bool(q) {
                        syndrome[u] ^= true;
                        if let Some(v) = v {
                            syndrome[v] ^= true;
                        }
                    }
                }
            }
            let events: Vec<usize> = (0..g.n).filter(|&x| syndrome[x]).collect();
            // The oracle's events: real nodes only, after the negative edges' flips.
            let t: Vec<usize> = real_nodes
                .iter()
                .copied()
                .filter(|&x| syndrome[x] ^ flips[x])
                .collect();
            if t.len() > max_events {
                continue;
            }
            c.largest = c.largest.max(t.len());
            c.large += (t.len() >= 14) as usize;
            c.negative += (base_w < 0) as usize;
            c.boundary_nodes += !boundary_nodes.is_empty() as usize;
            let got = m.decode_with_weight(&events);
            match oracle(&d, g.n, &t) {
                None => {
                    assert!(
                        got.is_err(),
                        "case {case}: {events:?} decoded as {got:?} but has no correction"
                    );
                    c.unmatchable += 1;
                }
                Some((w, masks)) => {
                    let (obs, weight) =
                        got.unwrap_or_else(|e| panic!("case {case}: {events:?}: {e}"));
                    let masks = xor_sets(masks, 1 << base_o);
                    c.degenerate += (masks.count_ones() > 1) as usize;
                    assert_eq!(
                        weight,
                        (w + base_w) as f64,
                        "case {case} (seed {seed}): events {events:?}"
                    );
                    assert!(
                        masks >> obs & 1 == 1,
                        "case {case} (seed {seed}): events {events:?}: observables {obs} \
                         not among {masks:08b} at weight {weight}"
                    );
                }
            }
            c.shots += 1;
        }
    }
    c
}

#[test]
fn matches_the_exact_oracle_on_larger_graphs() {
    let c = run(17, 400, 18);
    println!("{c:?}");
    assert!(c.shots > 7000 && c.unmatchable > 300 && c.largest == 18 && c.large > 1000);
    assert!(c.negative > 2000 && c.shots - c.negative > 2000);
    assert!(c.boundary_nodes > 1000 && c.degenerate > 200);
}

/// The oracle itself, against edge-subset enumeration on graphs small enough for both.
#[test]
fn oracle_agrees_with_enumeration() {
    let mut rng = StdRng::seed_from_u64(3);
    for _ in 0..300 {
        let n = rng.gen_range(2..=7);
        let mut edges = Vec::new();
        for _ in 0..rng.gen_range(1..=12) {
            let u = rng.gen_range(0..n);
            let v = if rng.gen_bool(0.25) {
                n
            } else {
                (u + rng.gen_range(1..n)) % n
            };
            edges.push((u, v, rng.gen_range(1..=6), rng.gen_range(0..8u8)));
        }
        let d = shortest_paths(n, &edges);
        // Enumeration: every edge subset, its syndrome on the real nodes.
        let mut best: Vec<Option<(i64, Masks)>> = vec![None; 1 << n];
        for subset in 0u32..(1 << edges.len()) {
            let (mut syn, mut w, mut o) = (0usize, 0i64, 0u8);
            for (k, &(u, v, ew, eo)) in edges.iter().enumerate() {
                if subset >> k & 1 == 1 {
                    syn ^= 1 << u;
                    if v < n {
                        syn ^= 1 << v;
                    }
                    w += ew;
                    o ^= eo;
                }
            }
            let slot = &mut best[syn];
            match slot {
                Some((bw, set)) if *bw == w => *set |= 1 << o,
                Some((bw, _)) if *bw < w => {}
                _ => *slot = Some((w, 1 << o)),
            }
        }
        for (syn, want) in best.iter().enumerate() {
            let events: Vec<usize> = (0..n).filter(|&x| syn >> x & 1 == 1).collect();
            assert_eq!(oracle(&d, n, &events), *want, "{edges:?} {events:?}");
        }
    }
}
