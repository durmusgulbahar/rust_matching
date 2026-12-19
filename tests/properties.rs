//! Properties every answer must have, on random graphs and syndromes, with no reference
//! decoder:
//!
//! - the solution's edges flip exactly the detection events (boundary nodes aside);
//! - the reported weight is the sum of those edges' weights, and the prediction the XOR
//!   of their observables;
//! - no correction weighs less: the edges flipped to make a syndrome weigh at least the
//!   reported weight;
//! - relabelling the nodes leaves the weight unchanged;
//! - scaling integral weights by c scales the weight by c and keeps the prediction;
//! - decoding is deterministic: again, on a clone, in another shot order, on other
//!   threads, and with the events in another order;
//! - events on boundary nodes are ignored.

use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use rust_matching::{Error, Matching, MergeStrategy};

/// An edge as given to the decoder: (u, v or None for the boundary, weight, observables).
type Edge = (usize, Option<usize>, f64, Vec<usize>);

struct Case {
    n: usize,
    edges: Vec<Edge>,
    boundary_nodes: Vec<usize>,
}

impl Case {
    fn random(rng: &mut StdRng, integral: bool) -> Case {
        let n = rng.gen_range(2..=80);
        let boundary_nodes: Vec<usize> = if rng.gen_bool(0.3) {
            let mut b: Vec<usize> = (0..rng.gen_range(1..=3))
                .map(|_| rng.gen_range(0..n))
                .collect();
            b.sort();
            b.dedup();
            b
        } else {
            vec![]
        };
        let is_b = |x: usize| boundary_nodes.contains(&x);
        let negative = rng.gen_bool(0.5);
        let mut edges = Vec::new();
        let mut used = std::collections::HashSet::new();
        // One way to the boundary per node at most, so the edge the decoder reports as
        // `(u, None)` is known.
        let mut to_boundary = vec![false; n];
        for _ in 0..rng.gen_range(1..=3 * n) {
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
            let ends_b = |x: usize| is_b(x);
            let (a, b) = (is_b(u), v.is_none_or(ends_b));
            if a && b {
                continue; // between boundary nodes or a boundary node and the boundary
            }
            if a || b {
                let real = if a { v.unwrap() } else { u };
                if to_boundary[real] {
                    continue;
                }
                to_boundary[real] = true;
            }
            let boundary_edge = a || b;
            let mut w = if integral {
                rng.gen_range(1..=20) as f64
            } else {
                rng.gen_range(0.01..10.0)
            };
            if negative && !boundary_edge && rng.gen_bool(0.08) {
                w = -w;
            }
            let obs: Vec<usize> = (0..4).filter(|_| rng.gen_bool(0.2)).collect();
            edges.push((u, v, w, obs));
        }
        Case {
            n,
            edges,
            boundary_nodes,
        }
    }

    fn build(&self, relabel: &[usize], scale: f64) -> Matching {
        let mut m = Matching::new();
        for (u, v, w, obs) in &self.edges {
            let r = match v {
                Some(v) => m.add_edge(
                    relabel[*u],
                    relabel[*v],
                    obs,
                    w * scale,
                    None,
                    MergeStrategy::Disallow,
                ),
                None => {
                    m.add_boundary_edge(relabel[*u], obs, w * scale, None, MergeStrategy::Disallow)
                }
            };
            r.unwrap();
        }
        if !self.boundary_nodes.is_empty() {
            let b: Vec<usize> = self.boundary_nodes.iter().map(|&x| relabel[x]).collect();
            m.set_boundary_nodes(&b);
        }
        m
    }

    fn identity(&self) -> Vec<usize> {
        (0..self.n).collect()
    }

    /// The weight and observables of the decoder's edge `(u, v)`, `v` None for the
    /// boundary (directly or through a boundary node).
    fn lookup(&self, u: usize, v: Option<usize>) -> (f64, u64) {
        let is_b = |x: Option<usize>| x.is_none_or(|x| self.boundary_nodes.contains(&x));
        let found = self.edges.iter().find(|(a, b, _, _)| match v {
            Some(v) => (*a == u && *b == Some(v)) || (*a == v && *b == Some(u)),
            None => (*a == u && is_b(*b)) || (b.is_some_and(|b| b == u) && is_b(Some(*a))),
        });
        let (_, _, w, obs) = found.unwrap_or_else(|| panic!("no edge ({u}, {v:?})"));
        (*w, obs.iter().fold(0, |m, &k| m ^ 1 << k))
    }

    /// A syndrome made by flipping random edges, and the weight of those edges.
    fn flipped_syndrome(&self, rng: &mut StdRng) -> (Vec<usize>, f64) {
        let q = rng.gen_range(0.01..0.2);
        let mut syndrome = vec![false; self.n];
        let mut weight = 0.0;
        for (u, v, w, _) in &self.edges {
            if rng.gen_bool(q) {
                syndrome[*u] ^= true;
                if let Some(v) = v {
                    syndrome[*v] ^= true;
                }
                weight += w;
            }
        }
        let events = (0..self.n)
            .filter(|&x| syndrome[x] && !self.boundary_nodes.contains(&x))
            .collect();
        (events, weight)
    }

    /// Random events on the graph's nodes (nodes past the last edge are not in it).
    fn random_syndrome(&self, rng: &mut StdRng) -> Vec<usize> {
        let q = rng.gen_range(0.0..0.5);
        let nodes = self
            .edges
            .iter()
            .flat_map(|(u, v, _, _)| [Some(*u), *v])
            .flatten()
            .chain(self.boundary_nodes.iter().copied())
            .max()
            .map_or(0, |x| x + 1);
        (0..nodes)
            .filter(|x| !self.boundary_nodes.contains(x) && rng.gen_bool(q))
            .collect()
    }
}

/// Largest error in a reported weight: each edge weight is rounded to a grid of
/// `max |w| / (2^24 - 1)`, as PyMatching does.
fn tolerance(case: &Case, edges: usize) -> f64 {
    let max = case.edges.iter().fold(0f64, |m, e| m.max(e.2.abs()));
    (edges + case.edges.len()) as f64 * max / ((1u64 << 24) - 1) as f64 + 1e-12
}

#[test]
fn solutions_explain_the_syndrome_and_carry_the_weight() {
    let mut rng = StdRng::seed_from_u64(101);
    let (mut shots, mut negative_shots, mut nonzero, mut tie_differs) = (0, 0, 0, 0);
    for case_no in 0..600 {
        let integral = case_no % 2 == 0;
        let case = Case::random(&mut rng, integral);
        let mut m = case.build(&case.identity(), 1.0);
        let has_negative = case.edges.iter().any(|e| e.2 < 0.0);
        for k in 0..20 {
            let (events, flipped_weight) = if k % 2 == 0 {
                case.flipped_syndrome(&mut rng)
            } else {
                (case.random_syndrome(&mut rng), f64::INFINITY)
            };
            let Ok((obs, weight)) = m.decode_with_weight(&events) else {
                assert!(
                    k % 2 == 1,
                    "case {case_no}: a flipped syndrome has a correction"
                );
                continue;
            };
            let edges = m.decode_to_edges(&events).unwrap();
            // The edges flip exactly the events.
            let mut parity = vec![false; case.n];
            let (mut sum, mut mask) = (0.0, 0u64);
            for &(u, v) in &edges {
                parity[u] ^= true;
                if let Some(v) = v {
                    parity[v] ^= true;
                }
                let (w, o) = case.lookup(u, v);
                sum += w;
                mask ^= o;
            }
            for (x, &flipped) in parity.iter().enumerate() {
                if !case.boundary_nodes.contains(&x) {
                    assert_eq!(
                        flipped,
                        events.contains(&x),
                        "case {case_no}: node {x}, events {events:?}, edges {edges:?}"
                    );
                }
            }
            // The prediction comes from the flooder's regions, the edges from a separate
            // shortest-path search between the matched pairs (as in PyMatching). When
            // several shortest paths tie (integral weights), the two may be different
            // optimal corrections, with different observables. PyMatching does the same.
            if integral {
                tie_differs += (mask != obs) as usize;
            } else {
                assert_eq!(mask, obs, "case {case_no}: observables of the edges");
            }
            if integral {
                assert_eq!(sum, weight, "case {case_no}: weight of the edges");
            } else {
                assert!(
                    (sum - weight).abs() <= tolerance(&case, edges.len()),
                    "case {case_no}: edges weigh {sum}, reported {weight}"
                );
            }
            // No correction weighs less than the reported one.
            assert!(
                weight <= flipped_weight + tolerance(&case, case.edges.len()),
                "case {case_no}: {weight} > {flipped_weight}"
            );
            shots += 1;
            negative_shots += has_negative as usize;
            nonzero += !edges.is_empty() as usize;
        }
    }
    println!(
        "{shots} shots, {negative_shots} with negative edges, {nonzero} with edges, \
         {tie_differs} where the edges are another optimal correction"
    );
    assert!(shots > 8000 && negative_shots > 3000 && nonzero > 6000);
}

#[test]
fn relabelling_and_scaling_keep_the_answer() {
    let mut rng = StdRng::seed_from_u64(202);
    let mut shots = 0;
    for case_no in 0..400 {
        let case = Case::random(&mut rng, true);
        let mut m = case.build(&case.identity(), 1.0);
        let mut relabel = case.identity();
        relabel.shuffle(&mut rng);
        let mut relabelled = case.build(&relabel, 1.0);
        let c = rng.gen_range(2..=7) as f64;
        let mut scaled = case.build(&case.identity(), c);
        for _ in 0..20 {
            let events = case.random_syndrome(&mut rng);
            let got = m.decode_with_weight(&events);
            let mapped: Vec<usize> = events.iter().map(|&x| relabel[x]).collect();
            match (&got, relabelled.decode_with_weight(&mapped)) {
                (Ok((_, w)), Ok((_, w2))) => assert_eq!(*w, w2, "case {case_no}: relabelled"),
                (Err(_), Err(_)) => {}
                (a, b) => panic!("case {case_no}: {a:?} vs relabelled {b:?}"),
            }
            match (&got, scaled.decode_with_weight(&events)) {
                (Ok((o, w)), Ok((o2, w2))) => {
                    assert_eq!((*o, w * c), (o2, w2), "case {case_no}: scaled by {c}")
                }
                (Err(_), Err(_)) => {}
                (a, b) => panic!("case {case_no}: {a:?} vs scaled {b:?}"),
            }
            shots += 1;
        }
    }
    assert!(shots >= 8000);
}

#[test]
fn decoding_is_deterministic() {
    let mut rng = StdRng::seed_from_u64(303);
    let mut checked = 0;
    for case_no in 0..200 {
        let case = Case::random(&mut rng, case_no % 2 == 0);
        let mut m = case.build(&case.identity(), 1.0);
        let shots: Vec<Vec<usize>> = (0..30).map(|_| case.random_syndrome(&mut rng)).collect();
        let first: Vec<_> = shots.iter().map(|s| m.decode_with_weight(s)).collect();
        // Again, in reverse order, and on a clone.
        let mut clone = m.clone();
        for (s, want) in shots.iter().zip(&first).rev() {
            assert_eq!(&m.decode_with_weight(s), want, "case {case_no}: again");
            assert_eq!(&clone.decode_with_weight(s), want, "case {case_no}: clone");
        }
        // Events in another order, and events on boundary nodes added.
        for (s, want) in shots.iter().zip(&first) {
            let mut shuffled = s.clone();
            shuffled.shuffle(&mut rng);
            assert_eq!(
                &m.decode_with_weight(&shuffled),
                want,
                "case {case_no}: order"
            );
            if !case.boundary_nodes.is_empty() {
                let mut with_b = s.clone();
                with_b.extend(&case.boundary_nodes);
                with_b.sort();
                assert_eq!(
                    &m.decode_with_weight(&with_b),
                    want,
                    "case {case_no}: boundary"
                );
            }
            checked += 1;
        }
        // On other threads, each with its own clone.
        std::thread::scope(|scope| {
            for t in 0..4 {
                let mut mine = m.clone();
                let (shots, first) = (&shots, &first);
                scope.spawn(move || {
                    for (s, want) in shots.iter().zip(first).skip(t) {
                        assert_eq!(
                            &mine.decode_with_weight(s),
                            want,
                            "case {case_no}: thread {t}"
                        );
                    }
                });
            }
        });
    }
    assert!(checked >= 6000);
}

/// Past 64 observables predictions come from the solution's edges instead of masks, as in
/// PyMatching. Each observable `k` here becomes two, `k + 100` and `k + 2^40`. The
/// prediction must be the XOR of the observables of [`Matching::decode_to_edges`]'s edges,
/// mapped the same way. With non-integral weights, where equally good solutions don't
/// occur, it must also be the mask prediction. (With ties the shortest path between two
/// matched nodes may differ from the one the masks followed.) A negative self-loop is
/// added to some graphs: it is always in the solution but on no path.
#[test]
fn many_observables_predict_from_the_solution_edges() {
    const OFFSETS: [usize; 2] = [100, 1 << 40];
    let widen = |mask: u64| {
        let mut v: Vec<usize> = (0..64)
            .filter(|k| mask >> k & 1 == 1)
            .flat_map(|k| OFFSETS.map(|o| k + o))
            .collect();
        v.sort();
        v
    };
    let mut rng = StdRng::seed_from_u64(404);
    let (mut shots, mut flips, mut ties) = (0, 0, 0);
    for case_no in 0..400 {
        let integral = case_no % 2 == 0;
        let mut case = Case::random(&mut rng, integral);
        // A self-loop on a boundary node is dropped, like any edge between boundary nodes.
        let mut self_loop = false;
        if case_no % 3 == 0 {
            let u = rng.gen_range(0..case.n);
            case.edges.push((u, Some(u), -2.0, vec![3]));
            self_loop = !case.boundary_nodes.contains(&u);
        }
        let mut m = Matching::new();
        let mut big = Matching::new();
        for (u, v, w, obs) in &case.edges {
            let wide: Vec<usize> = obs.iter().flat_map(|&k| OFFSETS.map(|o| k + o)).collect();
            for (g, o) in [(&mut m, obs), (&mut big, &wide)] {
                match v {
                    Some(v) => g.add_edge(*u, *v, o, *w, None, MergeStrategy::Disallow),
                    None => g.add_boundary_edge(*u, o, *w, None, MergeStrategy::Disallow),
                }
                .unwrap();
            }
        }
        if !case.boundary_nodes.is_empty() {
            m.set_boundary_nodes(&case.boundary_nodes);
            big.set_boundary_nodes(&case.boundary_nodes);
        }
        // Without observables at all the graph stays small.
        assert_eq!(
            big.decode(&[]).is_err(),
            big.num_observables() > 64,
            "case {case_no}: u64 predictions"
        );
        for _ in 0..20 {
            let events = case.random_syndrome(&mut rng);
            match (m.decode(&events), big.decode_to_observables(&events)) {
                (Ok(mask), Ok(got)) => {
                    let edges = m.decode_to_edges(&events).unwrap();
                    let from_edges = edges
                        .iter()
                        .fold(0u64, |x, &(u, v)| x ^ case.lookup(u, v).1)
                        ^ if self_loop { 1 << 3 } else { 0 };
                    assert_eq!(got, widen(from_edges), "case {case_no}: events {events:?}");
                    if integral {
                        ties += (from_edges != mask) as usize;
                    } else {
                        assert_eq!(from_edges, mask, "case {case_no}: events {events:?}");
                    }
                    // At most 64 observables, the list is the mask's.
                    let small = m.decode_to_observables(&events).unwrap();
                    assert_eq!(
                        small,
                        (0..64).filter(|k| mask >> k & 1 == 1).collect::<Vec<_>>()
                    );
                    flips += (mask != 0) as usize;
                }
                (Err(_), Err(_)) => {}
                (a, b) => panic!("case {case_no}: masks {a:?}, edges {b:?}"),
            }
            shots += 1;
        }
    }
    println!("{shots} shots, {flips} with flips, {ties} ties resolved differently");
    assert!(shots == 8000 && flips > 2000 && ties > 0);
}

/// `decode_batch` gives what decoding shot by shot gives, packed; with junk in the padding
/// bits, with any number of observables (some graphs here have observables past 64), and
/// failing as a whole when one shot fails.
#[test]
fn batches_decode_like_single_shots() {
    let mut rng = StdRng::seed_from_u64(505);
    let (mut batches, mut shots, mut failed) = (0, 0, 0);
    for case_no in 0..300 {
        let mut case = Case::random(&mut rng, case_no % 2 == 0);
        if case_no % 4 == 0 {
            for (_, _, _, obs) in &mut case.edges {
                obs.iter_mut().for_each(|k| *k += 70); // past 64
            }
        }
        let mut m = case.build(&case.identity(), 1.0);
        let num_detectors = case.n + rng.gen_range(0..10); // the graph may be smaller
        let stride = num_detectors.div_ceil(8);
        // Mostly syndromes made by flipping edges, which have a perfect matching.
        let syndromes: Vec<Vec<usize>> = (0..rng.gen_range(1..30))
            .map(|_| {
                if rng.gen_bool(0.98) {
                    case.flipped_syndrome(&mut rng).0
                } else {
                    case.random_syndrome(&mut rng)
                }
            })
            .collect();
        let mut packed = vec![0u8; syndromes.len() * stride];
        for (j, events) in syndromes.iter().enumerate() {
            for &d in events {
                packed[j * stride + d / 8] |= 1 << (d % 8);
            }
            if !num_detectors.is_multiple_of(8) {
                packed[j * stride + stride - 1] |= rng.r#gen::<u8>() << (num_detectors % 8);
            }
        }
        let single: Result<Vec<Vec<usize>>, _> = syndromes
            .iter()
            .map(|e| m.decode_to_observables(e))
            .collect();
        let out_stride = m.num_observables().div_ceil(8);
        for batch in [
            m.decode_batch(&packed, num_detectors),
            m.decode_batch_correlated(&packed, num_detectors),
        ] {
            match (&single, batch) {
                (Ok(single), Ok(out)) => {
                    assert_eq!(out.len(), syndromes.len() * out_stride, "case {case_no}");
                    for (j, want) in single.iter().enumerate() {
                        let got: Vec<usize> = (0..out_stride * 8)
                            .filter(|&k| out[j * out_stride + k / 8] >> (k % 8) & 1 == 1)
                            .collect();
                        assert_eq!(&got, want, "case {case_no}: shot {j}");
                    }
                }
                (Err(e), Err(b)) => {
                    assert_eq!(e, &b, "case {case_no}");
                    failed += 1;
                }
                (a, b) => panic!("case {case_no}: shots {a:?}, batch {b:?}"),
            }
            batches += 1;
        }
        shots += syndromes.len();
        // A buffer that isn't a whole number of shots, and shots of no detectors.
        if packed.len() > 1 && stride > 1 {
            let short = m.decode_batch(&packed[..packed.len() - 1], num_detectors);
            assert!(
                matches!(short, Err(Error::InvalidSyndrome(_))),
                "case {case_no}"
            );
        }
        assert!(matches!(
            m.decode_batch(&[], 0),
            Err(Error::InvalidSyndrome(_))
        ));
    }
    println!("{batches} batches, {shots} shots, {failed} failed batches");
    assert!(batches == 600 && failed > 20 && failed < 300);
}
