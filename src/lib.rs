//! Minimum-weight perfect matching decoder for quantum error correction: a Rust port of
//! PyMatching 2's sparse blossom algorithm.
//!
//! [`Matching`] is PyMatching's `Matching`: a graph built edge by edge or from a detector
//! error model ([`Dem`], Stim's `.dem` format). Decoding gives the same predictions and
//! weights as PyMatching 2.4, bit for bit. Weights are discretized the same way
//! (integers up to 2^24), so ties are broken the same way too.
//!
//! ```
//! use rust_matching::{Dem, Matching};
//!
//! // A distance-3 repetition code: three bits, two parity checks.
//! let dem: Dem = "error(0.1) D0 L0\nerror(0.1) D0 D1\nerror(0.1) D1".parse().unwrap();
//! let mut m = Matching::from_dem(&dem).unwrap();
//! assert_eq!(m.decode(&[0]).unwrap(), 1); // the first bit flipped: observable 0 flips
//! assert_eq!(m.decode(&[0, 1]).unwrap(), 0); // the middle bit
//! ```
//!
//! Correlated matching (PyMatching's `enable_correlations`, two-pass matching) and
//! decoding to edges are ported too.
//!
//! Derived from PyMatching (<https://github.com/oscarhiggott/PyMatching>),
//! Copyright 2022 PyMatching Contributors, licensed under the Apache License 2.0.
//! Changes: translated from C++ to Rust; pointers replaced by arena indices; the graph
//! stored in compressed rows; observables added by edge merges are counted. See NOTICE.
//!
//! Any number of observables: [`Matching::decode`] gives the prediction as a 64-bit mask,
//! [`Matching::decode_to_observables`] as a list, for graphs with more too.
#![warn(missing_docs)]

pub mod dem;
mod error;
mod flooder;
mod mwpm;
mod search;
mod state;

pub use dem::{Dem, DemInstruction};
pub use error::Error;

use dem::{OBSERVABLE_BIT, SEPARATOR};
use flooder::{NONE, Solver};
use search::ImpliedWeight;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

/// The largest node index, 2^24 - 1: 50 times a distance-25 memory experiment of 1000
/// rounds. Memory grows with the largest index used, not the number of nodes, to some
/// 4 GB here: without a limit, a line of text could ask for a terabyte.
pub const MAX_NODE_INDEX: usize = (1 << 24) - 1;

/// The most edges of a graph.
pub const MAX_EDGES: usize = 1 << 25;

/// The most pairs of correlated edges a model may have, counted in both orders. An error
/// decomposed into n parts has n^2 of them.
pub const MAX_CORRELATED_PAIRS: usize = 1 << 26;

/// The deepest nesting of `repeat` blocks. Walking a model is recursive.
pub const MAX_BLOCK_DEPTH: usize = 256;

/// The most bytes of predictions [`Matching::decode_batch`] returns, unless the shots
/// themselves take more.
pub const MAX_BATCH_OUTPUT: usize = 1 << 30;

/// The most steps loading a detector error model may take: one per instruction and one per
/// target of an error, with `repeat` blocks expanded, plus one per iteration of each block,
/// even an empty one. 2^30 is about 14 times a distance-25 memory experiment of 1000
/// rounds, which reaches [`MAX_EDGES`] before. A model above the limit is refused rather
/// than loaded for minutes.
pub const MAX_LOAD_STEPS: u64 = 1 << 30;

/// The most observables [`Matching::decode_batch`] packs into its predictions.
pub const MAX_PACKED_OBSERVABLES: usize = 1 << 20;

/// The largest absolute edge weight (PyMatching's `MAX_USER_EDGE_WEIGHT`).
pub const MAX_EDGE_WEIGHT: f64 = ((1u32 << 24) - 1) as f64;

/// Node index standing for the virtual boundary.
const BOUNDARY: usize = usize::MAX;

/// What to do when an edge is added between two nodes that already have one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MergeStrategy {
    /// Fail.
    Disallow,
    /// Both edges are independent errors: combine weights (and probabilities); keep the
    /// existing observables.
    Independent,
    /// Keep the new edge only if its weight is smaller.
    SmallestWeight,
    /// Keep the existing edge.
    KeepOriginal,
    /// Keep the new edge.
    Replace,
}

#[derive(Clone, Debug)]
struct UserEdge {
    u: usize,
    v: usize,
    observables: Vec<usize>,
    weight: f64,
    probability: f64,
    /// Correlated matching: `(node1, node2, q)` for other edges, `q` the probability that
    /// they flip given that this one did (`node2` may be the boundary).
    implied: Vec<(usize, usize, f64)>,
}

/// Memory of a node and of an edge in the decoder, roughly.
const NODE_BYTES: usize = 200;
const EDGE_BYTES: usize = 64;

/// Probability that both edges flip, by pair of edges (PyMatching's `joint_probabilites`).
type JointProbabilities = BTreeMap<(usize, usize), BTreeMap<(usize, usize), f64>>;

fn bernoulli_xor(p1: f64, p2: f64) -> f64 {
    p1 * (1.0 - p2) + p2 * (1.0 - p1)
}

/// Weight of an edge that flips with probability `q`, given that the first pass used an
/// edge correlated with it. Never negative: the probability is at most 0.5.
fn implied_weight(q: f64, reweighting_strength: f64) -> f64 {
    let q = reweighting_strength * q;
    let q = if q < 0.5 { q } else { 0.5 };
    ((1.0 - q) / q).ln()
}

/// Weight of two independent parallel edges with weights `a` and `b`
/// (log-likelihood ratios), as PyMatching computes it.
pub fn merge_weights(a: f64, b: f64) -> f64 {
    let sign = 1f64.copysign(a) * 1f64.copysign(b);
    let signed_min = sign * a.abs().min(b.abs());
    signed_min + (1.0 + (-(a + b).abs()).exp()).ln() - (1.0 + (-(a - b).abs()).exp()).ln()
}

fn valid_probability(p: f64) -> bool {
    (0.0..=1.0).contains(&p)
}

fn edge_name(u: usize, v: usize) -> String {
    if v == BOUNDARY {
        format!("({u}, boundary)")
    } else {
        format!("({u}, {v})")
    }
}

fn edge_data(e: &UserEdge) -> EdgeData<'_> {
    EdgeData {
        weight: e.weight,
        probability: valid_probability(e.probability).then_some(e.probability),
        observables: &e.observables,
    }
}

/// An edge as stored in a [`Matching`], given by [`Matching::edge`] and [`Matching::edges`].
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct EdgeData<'a> {
    /// The weight, after any merges.
    pub weight: f64,
    /// The error probability, `None` if not given (or merged with an edge without one).
    pub probability: Option<f64>,
    /// The observables the edge flips.
    pub observables: &'a [usize],
}

/// A matching graph and its decoder.
///
/// Cloning is cheap in memory: clones share the graph (copied only when a clone changes
/// it) and each gets its own decoder state, so one clone per thread is the way to decode
/// in parallel.
#[derive(Clone)]
pub struct Matching {
    graph: Arc<Graph>,
    solver: Option<Solver>,
    reweighting_strength: f64,
}

impl Default for Matching {
    fn default() -> Matching {
        Matching {
            graph: Arc::default(),
            solver: None,
            reweighting_strength: 1.0,
        }
    }
}

/// The graph as the user built it (PyMatching's `UserGraph`).
#[derive(Clone, Default)]
struct Graph {
    num_nodes: usize,
    num_observables: usize,
    edges: Vec<UserEdge>,
    index: HashMap<(usize, usize), usize>,
    boundary: BTreeSet<usize>,
    ignored_hyperedges: usize,
    /// Loaded from a detector error model with correlations.
    correlations: bool,
    /// Loaded from a detector error model without correlations: correlated decoding is
    /// refused (PyMatching's `loaded_from_dem_without_correlations`).
    loaded_without_correlations: bool,
}

impl std::fmt::Debug for Matching {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Matching")
            .field("num_nodes", &self.num_nodes())
            .field("num_detectors", &self.num_detectors())
            .field("num_observables", &self.num_observables())
            .field("num_edges", &self.num_edges())
            .field("has_correlations", &self.has_correlations())
            .finish_non_exhaustive()
    }
}

impl Matching {
    /// An empty graph, to fill with [`add_edge`](Self::add_edge) and
    /// [`add_boundary_edge`](Self::add_boundary_edge).
    pub fn new() -> Matching {
        Matching::default()
    }

    /// The graph of a detector error model, as `pymatching.Matching.from_detector_error_model`
    /// builds it: an error with one detector is a boundary edge, one with two an edge,
    /// weight `ln((1-p)/p)`; parallel edges are merged as independent errors. Errors with
    /// more than two detectors in a part are ignored, as PyMatching does
    /// ([`Matching::ignored_hyperedges`] counts them): decompose them first.
    pub fn from_dem(dem: &Dem) -> Result<Matching, Error> {
        Matching::load_dem(dem, false)
    }

    /// The graph of a detector error model for correlated matching, as
    /// `pymatching.Matching.from_detector_error_model(dem, enable_correlations=True)`
    /// builds it. Errors must be decomposed into parts of at most two detectors (Stim's
    /// `decompose_errors`); each part is an edge as in [`Matching::from_dem`], and parts of
    /// one error are recorded as correlated: when the first pass of
    /// [`Matching::decode_correlated`] uses an edge, the edges correlated with it get
    /// weight `ln((1-q)/q)`, `q` the probability that they flip given that it did (at most
    /// 0.5; see [`Matching::set_reweighting_strength`]). Errors with probability above 0.5, undecomposed hyperedges and parts without
    /// detectors are refused, as PyMatching does.
    pub fn from_dem_with_correlations(dem: &Dem) -> Result<Matching, Error> {
        Matching::load_dem(dem, true)
    }

    fn load_dem(dem: &Dem, correlations: bool) -> Result<Matching, Error> {
        let size = Size::of(dem, 0)?;
        if size.steps > MAX_LOAD_STEPS as u128 {
            return Err(Error::model(format!(
                "The detector error model takes {} steps to load, `repeat` blocks \
                 expanded: more than the {MAX_LOAD_STEPS} supported.",
                size.steps
            )));
        }
        if size.detectors > MAX_NODE_INDEX as u128 + 1 {
            return Err(Error::model(format!(
                "Detector D{} (shifts applied) is past the largest supported index \
                 {MAX_NODE_INDEX}.",
                size.detectors - 1
            )));
        }
        if correlations && size.pairs > MAX_LOAD_STEPS as u128 {
            return Err(too_many_pairs());
        }
        let mut loader = DemLoader {
            graph: Graph::default(),
            joint: JointProbabilities::new(),
            joint_pairs: 0,
            correlations,
            num_detectors: 0,
            num_observables: 0,
            shift: 0,
            dets: Vec::new(),
            obs: Vec::new(),
        };
        // `repeat` blocks are walked in order, as Stim's `flattened` expands them, without
        // building the expanded model.
        loader.walk(dem)?;
        let mut m = loader.graph;
        m.num_nodes = m.num_nodes.max(loader.num_detectors as usize);
        m.num_observables = m.num_observables.max(loader.num_observables as usize);
        if correlations {
            m.populate_implied_weights(&loader.joint);
            m.clear_rounded_weights();
            m.correlations = true;
        } else {
            m.loaded_without_correlations = true;
        }
        Ok(Matching {
            graph: Arc::new(m),
            ..Matching::default()
        })
    }

    /// Adds the edge `(u, v)`. `observables` are the observables it flips; `probability`
    /// is optional, as in PyMatching. Weights may be negative; above
    /// [`MAX_EDGE_WEIGHT`] in absolute value the edge is refused (PyMatching warns and skips it).
    pub fn add_edge(
        &mut self,
        u: usize,
        v: usize,
        observables: &[usize],
        weight: f64,
        probability: Option<f64>,
        merge: MergeStrategy,
    ) -> Result<(), Error> {
        if v > MAX_NODE_INDEX {
            // `v` would otherwise read as the boundary.
            return Err(Error::model(format!(
                "Edge ({u}, {v}) has a node past the largest supported index {MAX_NODE_INDEX}."
            )));
        }
        self.solver = None;
        Arc::make_mut(&mut self.graph).add(u, v, observables, weight, probability, merge)
    }

    /// Adds an edge from `u` to the boundary.
    pub fn add_boundary_edge(
        &mut self,
        u: usize,
        observables: &[usize],
        weight: f64,
        probability: Option<f64>,
        merge: MergeStrategy,
    ) -> Result<(), Error> {
        self.solver = None;
        Arc::make_mut(&mut self.graph).add(u, BOUNDARY, observables, weight, probability, merge)
    }

    /// Marks nodes as boundary nodes: detection events on them are ignored, and edges
    /// to them become boundary edges. An index past [`MAX_NODE_INDEX`] is an error when the
    /// decoder is built: in [`Matching::prepare`], or the next decode.
    pub fn set_boundary_nodes(&mut self, nodes: &[usize]) {
        let g = Arc::make_mut(&mut self.graph);
        g.boundary = nodes.iter().copied().collect();
        if let Some(&max) = g.boundary.iter().next_back() {
            g.num_nodes = g.num_nodes.max(max.saturating_add(1));
        }
        self.solver = None;
    }

    /// Makes the graph have at least `n` nodes, the ones not used by any edge included.
    pub fn ensure_num_nodes(&mut self, n: usize) -> Result<(), Error> {
        if n > MAX_NODE_INDEX + 1 {
            return Err(Error::model(format!(
                "{n} nodes: the largest supported index is {MAX_NODE_INDEX}."
            )));
        }
        let g = Arc::make_mut(&mut self.graph);
        g.num_nodes = g.num_nodes.max(n);
        self.solver = None;
        Ok(())
    }

    /// Makes the graph have at least `n` observables, the ones not on any edge included.
    pub fn ensure_num_observables(&mut self, n: usize) {
        let g = Arc::make_mut(&mut self.graph);
        g.num_observables = g.num_observables.max(n);
        self.solver = None;
    }

    /// Nodes: one past the largest node used, boundary nodes included.
    pub fn num_nodes(&self) -> usize {
        self.graph.num_nodes
    }
    /// Nodes that are not boundary nodes.
    pub fn num_detectors(&self) -> usize {
        self.graph.num_nodes - self.graph.boundary.len()
    }
    /// One past the largest observable used.
    pub fn num_observables(&self) -> usize {
        self.graph.num_observables
    }
    /// Edges, boundary edges included.
    pub fn num_edges(&self) -> usize {
        self.graph.edges.len()
    }
    /// The edge `(u, v)`, or `(u, boundary)` if `v` is `None`.
    pub fn edge(&self, u: usize, v: Option<usize>) -> Option<EdgeData<'_>> {
        let key = v.map_or((u, BOUNDARY), |v| (u.min(v), u.max(v)));
        Some(edge_data(&self.graph.edges[*self.graph.index.get(&key)?]))
    }

    /// Every edge as `(u, v, data)`, `v` `None` for the boundary, in the order they were
    /// first added. In an ordinary edge `u < v`.
    pub fn edges(&self) -> impl Iterator<Item = (usize, Option<usize>, EdgeData<'_>)> {
        self.graph.edges.iter().map(|e| match e.v {
            BOUNDARY => (e.u, None, edge_data(e)),
            v => (e.u.min(v), Some(e.u.max(v)), edge_data(e)),
        })
    }

    /// Error parts with more than two detectors left out by [`Matching::from_dem`].
    pub fn ignored_hyperedges(&self) -> usize {
        self.graph.ignored_hyperedges
    }

    fn is_boundary(&self, n: usize) -> bool {
        n == BOUNDARY || self.graph.boundary.contains(&n)
    }

    /// PyMatching's `get_edge_weight_normalising_constant`.
    fn normalising_constant(&self) -> Result<f64, Error> {
        let mut max_abs: f64 = 0.0;
        let mut all_integral = true;
        for e in &self.graph.edges {
            max_abs = max_abs.max(e.weight.abs());
            all_integral &= e.weight.round() == e.weight;
            for &(i, j, q) in &e.implied {
                // The scale does not depend on the reweighting strength.
                let w = implied_weight(q, 1.0);
                max_abs = max_abs.max(w.abs());
                all_integral &= w.round() == w;
                let Some(&k) = self.graph.index.get(&(i, j)) else {
                    let j = if j == BOUNDARY { -1 } else { j as i64 };
                    return Err(Error::model(format!(
                        "Edge rewrite rule refers to non-existent edge ({i}, {j})"
                    )));
                };
                if self.graph.edges[k].weight * w < 0.0 {
                    return Err(Error::Unsupported(
                        "Edge weight rewrite rules that change the sign of an edge weight \
                         are not currently supported."
                            .to_string(),
                    ));
                }
            }
        }
        if max_abs > MAX_EDGE_WEIGHT {
            return Err(Error::model(format!(
                "maximum absolute edge weight of {MAX_EDGE_WEIGHT} exceeded."
            )));
        }
        if all_integral {
            return Ok(1.0);
        }
        let nc = MAX_EDGE_WEIGHT / max_abs;
        if !nc.is_finite() {
            // Every weight is below about 1e-301: scaling them to integers overflows.
            return Err(Error::model(format!(
                "The largest absolute edge weight, {max_abs:e}, is too small to scale to \
                 integer weights."
            )));
        }
        Ok(nc)
    }

    /// Builds the decoder (PyMatching's `to_matching_graph` + `Mwpm`).
    fn build(&self) -> Result<Solver, Error> {
        // Observables are tracked as 64-bit masks while matching; with more, predictions
        // come from the solution's edges instead (PyMatching's search-graph path).
        let many = self.graph.num_observables > 64;
        let n = self.graph.num_nodes;
        if n > MAX_NODE_INDEX + 1 {
            return Err(Error::model(format!(
                "Node {} is past the largest supported index {MAX_NODE_INDEX}.",
                n - 1
            )));
        }
        // Reserved and freed again, never touched: an error where the many allocations
        // below would abort the process.
        if Vec::<u8>::new()
            .try_reserve_exact(n * NODE_BYTES + self.graph.edges.len() * EDGE_BYTES)
            .is_err()
        {
            return Err(Error::model(format!(
                "Not enough memory for a graph of {n} nodes and {} edges.",
                self.graph.edges.len()
            )));
        }
        let nc = self.normalising_constant()?;
        let mut adjacency: Vec<Vec<(u32, u32, u64)>> = vec![Vec::new(); n];
        let mut negative_events = BTreeSet::new();
        let mut negative_obs = BTreeSet::new();
        let mut negative_sum: i64 = 0;
        let toggle = |set: &mut BTreeSet<usize>, x: usize| {
            if !set.remove(&x) {
                set.insert(x);
            }
        };
        let mask = |obs: &[usize]| {
            if many {
                0
            } else {
                obs.iter().fold(0u64, |m, &k| m ^ (1u64 << k))
            }
        };
        let mut boundary_edges: Vec<Option<(i32, &UserEdge)>> = vec![None; n];
        let mut boundary_index = vec![0u32; if many { n } else { 0 }];
        let mut slot_edges: Vec<Vec<u32>> = vec![Vec::new(); if many { n } else { 0 }];
        let mut negative_loop_obs = BTreeSet::new();
        let mut negative_edges = Vec::new();
        for (i, e) in self.graph.edges.iter().enumerate() {
            let w = (e.weight * nc).round() as i32 * 2;
            let (b1, b2) = (self.is_boundary(e.u), self.is_boundary(e.v));
            let single = match (b1, b2) {
                (false, true) => Some(e.u),
                (true, false) => Some(e.v),
                (false, false) => None,
                (true, true) => continue,
            };
            if let Some(u) = single {
                if boundary_edges[u].is_none_or(|(old, _)| old > w) {
                    boundary_edges[u] = Some((w, e));
                    if many {
                        boundary_index[u] = i as u32;
                    }
                }
                continue;
            }
            if w < 0 {
                e.observables
                    .iter()
                    .for_each(|&k| toggle(&mut negative_obs, k));
                toggle(&mut negative_events, e.u);
                toggle(&mut negative_events, e.v);
                negative_sum += w as i64;
            }
            if e.u == e.v {
                if w < 0 {
                    e.observables
                        .iter()
                        .for_each(|&k| toggle(&mut negative_loop_obs, k));
                }
                continue;
            }
            if w < 0 {
                negative_edges.push((e.u as u32, e.v as u32));
            }
            let obs = mask(&e.observables);
            adjacency[e.u].push((e.v as u32, w.unsigned_abs(), obs));
            adjacency[e.v].push((e.u as u32, w.unsigned_abs(), obs));
            if many {
                slot_edges[e.u].push(i as u32);
                slot_edges[e.v].push(i as u32);
            }
        }
        for (u, b) in boundary_edges.iter().enumerate() {
            let Some((w, e)) = *b else { continue };
            let obs = &e.observables;
            if w < 0 {
                obs.iter().for_each(|&k| toggle(&mut negative_obs, k));
                toggle(&mut negative_events, u);
                negative_sum += w as i64;
                negative_edges.push((u as u32, NONE));
            }
            adjacency[u].insert(0, (NONE, w.unsigned_abs(), mask(obs)));
            if many {
                slot_edges[u].insert(0, boundary_index[u]);
            }
        }
        let mut s = Solver::new(adjacency);
        s.search.negative_edges = negative_edges;
        s.search.loaded_without_correlations = self.graph.loaded_without_correlations;
        self.convert_implied_weights(&mut s, &boundary_edges, nc)?;
        s.normalising_constant = nc * 2.0;
        if !self.graph.boundary.is_empty() {
            s.is_boundary_node = (0..n).map(|i| self.graph.boundary.contains(&i)).collect();
        }
        s.negative_events = negative_events.iter().map(|&d| d as u32).collect();
        if many {
            s.slot_edge = slot_edges.concat();
            s.negative_loop_obs = negative_loop_obs.into_iter().collect();
        } else {
            s.negative_obs_mask = negative_obs.iter().fold(0, |m, &k| m ^ (1u64 << k));
        }
        s.negative_weight_sum = negative_sum;
        Ok(s)
    }

    /// Gives every adjacency slot the rules of its edge, as weight slots and discretized
    /// weights (PyMatching's `convert_implied_weights`).
    fn convert_implied_weights(
        &self,
        s: &mut Solver,
        boundary_edges: &[Option<(i32, &UserEdge)>],
        nc: f64,
    ) -> Result<(), Error> {
        if self.graph.edges.iter().all(|e| e.implied.is_empty()) {
            return Ok(());
        }
        let slot = |s: &Solver, u: usize, v: u32| -> Option<u32> {
            let (a, b) = (s.adj_start[u] as usize, s.adj_start[u + 1] as usize);
            (a..b).find(|&i| s.adj_node[i] == v).map(|i| i as u32)
        };
        let node = |v: usize| if v == BOUNDARY { NONE } else { v as u32 };
        let mut rules: Vec<Vec<ImpliedWeight>> = vec![Vec::new(); s.adj_node.len()];
        let mut add_rules = |s: &Solver, at: u32, e: &UserEdge| -> Result<(), Error> {
            for &(i, j, q) in &e.implied {
                let w = implied_weight(q, self.reweighting_strength);
                let a = slot(s, i, node(j));
                let b = if j == BOUNDARY {
                    Some(NONE)
                } else {
                    slot(s, j, i as u32)
                };
                let (Some(a), Some(b)) = (a, b) else {
                    return Err(Error::model(format!(
                        "Edge rewrite rule refers to edge ({i}, {j}), which is not in the matching graph"
                    )));
                };
                // Saturates for tiny strengths; such a rule never lowers a weight.
                let weight = ((w * nc).round() * 2.0) as u32;
                rules[at as usize].push(ImpliedWeight { a, b, weight });
            }
            Ok(())
        };
        for e in &self.graph.edges {
            if e.implied.is_empty() || self.is_boundary(e.u) || self.is_boundary(e.v) || e.u == e.v
            {
                continue;
            }
            let (Some(uv), Some(vu)) = (slot(s, e.u, e.v as u32), slot(s, e.v, e.u as u32)) else {
                continue;
            };
            add_rules(s, uv, e)?;
            add_rules(s, vu, e)?;
        }
        for (u, b) in boundary_edges.iter().enumerate() {
            if let Some((_, e)) = b
                && let Some(at) = slot(s, u, NONE)
            {
                add_rules(s, at, e)?;
            }
        }
        let mut start = Vec::with_capacity(rules.len() + 1);
        start.push(0u32);
        let mut all = Vec::new();
        for r in rules {
            all.extend(r);
            start.push(all.len() as u32);
        }
        s.search.implied_start = start;
        s.search.implied = all;
        Ok(())
    }

    /// Builds the decoder now rather than at the first decode (useful before cloning).
    pub fn prepare(&mut self) -> Result<(), Error> {
        self.solver().map(|_| ())
    }

    fn solver(&mut self) -> Result<&mut Solver, Error> {
        if self.solver.is_none() {
            self.solver = Some(self.build()?);
        }
        Ok(self.solver.as_mut().unwrap())
    }

    /// Refuses the `u64` predictions when observables don't fit in 64 bits.
    fn masks_fit(&self) -> Result<(), Error> {
        if self.graph.num_observables > 64 {
            return Err(Error::Unsupported(format!(
                "{} observables do not fit in a 64-bit prediction: use \
                 decode_to_observables",
                self.graph.num_observables
            )));
        }
        Ok(())
    }

    /// Decodes one shot given the indices of the detectors that fired (distinct, any
    /// order): the observables flipped by a minimum-weight correction (bit `k` = observable
    /// `k`) and its weight. For at most 64 observables; see
    /// [`decode_to_observables`](Self::decode_to_observables) for more.
    pub fn decode_with_weight(&mut self, detection_events: &[usize]) -> Result<(u64, f64), Error> {
        self.masks_fit()?;
        let s = self.solver()?;
        let res = s.decode(&ascending(detection_events))?;
        Ok((res.obs, res.weight as f64 / s.normalising_constant))
    }

    /// Decodes one shot: the predicted observable flips, bit `k` = observable `k`.
    pub fn decode(&mut self, detection_events: &[usize]) -> Result<u64, Error> {
        Ok(self.decode_with_weight(detection_events)?.0)
    }

    /// Whether the graph was loaded with [`Matching::from_dem_with_correlations`].
    pub fn has_correlations(&self) -> bool {
        self.graph.correlations
    }

    /// How strongly correlated matching lowers the weights of correlated edges: 1, the
    /// default, is PyMatching's rule.
    pub fn reweighting_strength(&self) -> f64 {
        self.reweighting_strength
    }

    /// Sets how strongly correlated matching lowers weights. After the first pass, an edge
    /// that flips with probability `q` given the solution's edges is reweighted as if with
    /// probability `min(strength * q, 0.5)`. The default, 1, is PyMatching 2.4's rule, with
    /// identical predictions. The strength must be positive and finite; changing it rebuilds
    /// the decoder at the next decode. Plain matching is not affected.
    ///
    /// **Below 1 is safer at low physical error rates.** Under circuit-level noise the
    /// standard rule discounts several edges for the same first-pass edge, although only one
    /// of them can be explained by it. The second pass may then prefer a wrong correction
    /// made of discounted edges, and fail on `(d - 1) / 2` faults, which a distance `d` code
    /// should correct. The best strength falls with the error rate: see
    /// [arXiv:2610.26785](https://arxiv.org/abs/2610.26785), which introduces this
    /// parameter, and PyMatching's issue 193 and pull request 188.
    ///
    /// ```
    /// use rust_matching::{Dem, Matching};
    ///
    /// // D2 D3 flips with probability 0.4 given D0 D1.
    /// let dem: Dem = "error(0.14285714285714285) D0 D1
    /// error(0.14285714285714285) D2 D3
    /// error(0.08) D0 D1 ^ D2 D3".parse().unwrap();
    /// let mut m = Matching::from_dem_with_correlations(&dem).unwrap();
    /// m.set_reweighting_strength(0.5).unwrap();
    /// let (_, weight) = m.decode_correlated_with_weight(&[0, 1, 2, 3]).unwrap();
    /// // Both edges get the weight of probability 0.5 * 0.4.
    /// assert!((weight - 2.0 * (0.8f64 / 0.2).ln()).abs() < 1e-3);
    /// ```
    pub fn set_reweighting_strength(&mut self, strength: f64) -> Result<(), Error> {
        if !(strength > 0.0 && strength.is_finite()) {
            return Err(Error::Unsupported(format!(
                "The reweighting strength must be positive and finite, not {strength}."
            )));
        }
        if strength != self.reweighting_strength {
            self.reweighting_strength = strength;
            self.solver = None;
        }
        Ok(())
    }

    /// Two-pass correlated matching (PyMatching's `decode(..., enable_correlations=True)`):
    /// decode, lower the weights of the edges correlated with the solution's edges, decode
    /// again. Returns the predicted flips and the weight of the second solution, under
    /// the lowered weights. Refused for graphs from [`Matching::from_dem`]; on a graph
    /// built edge by edge there are no correlations and it equals [`Matching::decode_with_weight`].
    pub fn decode_correlated_with_weight(
        &mut self,
        detection_events: &[usize],
    ) -> Result<(u64, f64), Error> {
        self.masks_fit()?;
        let s = self.solver()?;
        let res = s.decode_correlated(&ascending(detection_events))?;
        Ok((res.obs, res.weight as f64 / s.normalising_constant))
    }

    /// [`Matching::decode_correlated_with_weight`] without the weight.
    pub fn decode_correlated(&mut self, detection_events: &[usize]) -> Result<u64, Error> {
        Ok(self.decode_correlated_with_weight(detection_events)?.0)
    }

    /// Decodes one shot to the indices of the observables predicted to flip, ascending.
    /// Works for any number of observables. Past 64 the prediction is read off the
    /// solution's edges, as PyMatching does, which takes longer than
    /// [`decode`](Self::decode); when equally good solutions exist, the edges between two
    /// matched nodes may then be another shortest path than the one `decode` follows.
    pub fn decode_to_observables(
        &mut self,
        detection_events: &[usize],
    ) -> Result<Vec<usize>, Error> {
        Ok(self.observables(detection_events, false)?.0)
    }

    /// [`Matching::decode_to_observables`], and the solution's weight.
    pub fn decode_to_observables_with_weight(
        &mut self,
        detection_events: &[usize],
    ) -> Result<(Vec<usize>, f64), Error> {
        self.observables(detection_events, false)
    }

    /// [`Matching::decode_to_observables`] with two-pass correlated matching.
    pub fn decode_to_observables_correlated(
        &mut self,
        detection_events: &[usize],
    ) -> Result<Vec<usize>, Error> {
        Ok(self.observables(detection_events, true)?.0)
    }

    /// [`Matching::decode_to_observables_correlated`], and the weight of the second
    /// solution, under the lowered weights.
    pub fn decode_to_observables_correlated_with_weight(
        &mut self,
        detection_events: &[usize],
    ) -> Result<(Vec<usize>, f64), Error> {
        self.observables(detection_events, true)
    }

    /// Decodes shots given bit-packed, as Stim writes them (its `b8` format, and
    /// `bit_packed=True` arrays): shot after shot, `ceil(num_detectors / 8)` bytes each,
    /// bit `k % 8` of byte `k / 8` set if detector `k` fired. Bits past `num_detectors` in
    /// a shot's last byte are ignored. Returns the predictions packed the same way,
    /// `ceil(num_observables / 8)` bytes a shot (PyMatching's `decode_batch` with
    /// `bit_packed_shots` and `bit_packed_predictions`). Works for any number of
    /// observables. Fails, for the whole batch, if any shot does.
    ///
    /// ```
    /// use rust_matching::{Dem, Matching};
    ///
    /// let dem: Dem = "error(0.1) D0 L0\nerror(0.1) D0 D1\nerror(0.1) D1".parse().unwrap();
    /// let mut m = Matching::from_dem(&dem).unwrap();
    /// // Three shots of two detectors, a byte each: D0; D0 and D1; nothing.
    /// let predictions = m.decode_batch(&[0b01, 0b11, 0b00], 2).unwrap();
    /// assert_eq!(predictions, [1, 0, 0]); // a byte each: observable 0 flips in the first
    /// ```
    pub fn decode_batch(&mut self, shots: &[u8], num_detectors: usize) -> Result<Vec<u8>, Error> {
        self.batch(shots, num_detectors, false)
    }

    /// [`Matching::decode_batch`] with two-pass correlated matching.
    pub fn decode_batch_correlated(
        &mut self,
        shots: &[u8],
        num_detectors: usize,
    ) -> Result<Vec<u8>, Error> {
        self.batch(shots, num_detectors, true)
    }

    fn batch(
        &mut self,
        shots: &[u8],
        num_detectors: usize,
        correlated: bool,
    ) -> Result<Vec<u8>, Error> {
        let stride = num_detectors.div_ceil(8);
        if stride == 0 || !shots.len().is_multiple_of(stride) {
            return Err(Error::InvalidSyndrome(format!(
                "{} bytes of shots do not divide into shots of {num_detectors} detectors \
                 ({stride} bytes each)",
                shots.len()
            )));
        }
        if self.graph.num_observables > MAX_PACKED_OBSERVABLES {
            return Err(Error::Unsupported(format!(
                "observable {} is too large to pack: decode_batch packs at most \
                 {MAX_PACKED_OBSERVABLES} observables (decode_to_observables has no limit)",
                self.graph.num_observables - 1
            )));
        }
        let out_stride = self.graph.num_observables.div_ceil(8);
        let mut out = Vec::new();
        let size = (shots.len() / stride).checked_mul(out_stride);
        if !size.is_some_and(|n| {
            n <= MAX_BATCH_OUTPUT.max(shots.len()) && out.try_reserve_exact(n).is_ok()
        }) {
            return Err(Error::Unsupported(format!(
                "the predictions of {} shots, {out_stride} bytes each, take too much memory: \
                 decode them in smaller batches",
                shots.len() / stride
            )));
        }
        let mut events = Vec::new();
        for shot in shots.chunks_exact(stride) {
            let start = out.len();
            out.resize(start + out_stride, 0u8);
            let prediction = &mut out[start..];
            events.clear();
            for (i, &byte) in shot.iter().enumerate() {
                let mut bits = byte;
                if i + 1 == stride && !num_detectors.is_multiple_of(8) {
                    bits &= (1u8 << (num_detectors % 8)) - 1;
                }
                while bits != 0 {
                    events.push(i * 8 + bits.trailing_zeros() as usize);
                    bits &= bits - 1;
                }
            }
            if self.graph.num_observables <= 64 {
                let mask = if correlated {
                    self.decode_correlated(&events)?
                } else {
                    self.decode(&events)?
                };
                prediction.copy_from_slice(&mask.to_le_bytes()[..prediction.len()]);
            } else {
                for k in self.observables(&events, correlated)?.0 {
                    prediction[k / 8] |= 1 << (k % 8);
                }
            }
        }
        Ok(out)
    }

    fn observables(
        &mut self,
        events: &[usize],
        correlated: bool,
    ) -> Result<(Vec<usize>, f64), Error> {
        if self.graph.num_observables <= 64 {
            let (m, weight) = if correlated {
                self.decode_correlated_with_weight(events)?
            } else {
                self.decode_with_weight(events)?
            };
            let mut observables = Vec::new();
            let mut rest = m;
            while rest != 0 {
                observables.push(rest.trailing_zeros() as usize);
                rest &= rest - 1;
            }
            return Ok((observables, weight));
        }
        self.solver()?;
        let s = self.solver.as_mut().unwrap();
        let events = ascending(events);
        let (edges, weight) = if correlated {
            s.decode_to_edges_correlated(&events)?
        } else {
            s.decode_to_edges(&events)?
        };
        // Every observable of every solution edge; those seen an odd number of times flip.
        // Sparse, since observable indices may be huge.
        let mut all = s.negative_loop_obs.clone();
        for (u, v) in edges {
            let start = s.adj_start[u as usize] as usize;
            let slot = if v == NONE {
                start // a boundary edge comes first in its row
            } else {
                start + s.index_of_neighbor(u, v)
            };
            all.extend(&self.graph.edges[s.slot_edge[slot] as usize].observables);
        }
        all.sort_unstable();
        let flipped = all
            .chunk_by(|a, b| a == b)
            .filter(|run| run.len() % 2 == 1)
            .map(|run| run[0])
            .collect();
        Ok((flipped, weight as f64 / s.normalising_constant))
    }

    /// The edges of a minimum-weight solution, as `(node, neighbor)` with `None` for the
    /// boundary, in PyMatching's `decode_to_edges_array` order.
    pub fn decode_to_edges(
        &mut self,
        detection_events: &[usize],
    ) -> Result<Vec<(usize, Option<usize>)>, Error> {
        let (edges, _) = self
            .solver()?
            .decode_to_edges(&ascending(detection_events))?;
        Ok(edges_out(edges))
    }

    /// The detection events matched to each other, as `(event, event)`, or to the
    /// boundary, as `(event, None)`, in PyMatching's `decode_to_matched_dets_array` order.
    /// A pair stands for a shortest path between its ends; for the edges of those paths see
    /// [`decode_to_edges`](Self::decode_to_edges). Events on boundary nodes are left out.
    /// Graphs with negative weights are refused, as in PyMatching: there the solution is
    /// not a pairing of the given events.
    ///
    /// ```
    /// use rust_matching::{Matching, MergeStrategy::Disallow};
    ///
    /// let mut m = Matching::new();
    /// m.add_boundary_edge(0, &[], 1.0, None, Disallow).unwrap();
    /// for u in 0..6 {
    ///     m.add_edge(u, u + 1, &[], 1.0, None, Disallow).unwrap();
    /// }
    /// let pairs = m.decode_to_matched_pairs(&[1, 4, 6]).unwrap();
    /// assert_eq!(pairs, [(1, None), (4, Some(6))]);
    /// ```
    pub fn decode_to_matched_pairs(
        &mut self,
        detection_events: &[usize],
    ) -> Result<Vec<(usize, Option<usize>)>, Error> {
        let pairs = self
            .solver()?
            .decode_to_matched_pairs(&ascending(detection_events))?;
        Ok(edges_out(pairs))
    }

    /// [`Matching::decode_to_matched_pairs`] with two-pass correlated matching: the pairs of
    /// the second pass.
    pub fn decode_to_matched_pairs_correlated(
        &mut self,
        detection_events: &[usize],
    ) -> Result<Vec<(usize, Option<usize>)>, Error> {
        let pairs = self
            .solver()?
            .decode_to_matched_pairs_correlated(&ascending(detection_events))?;
        Ok(edges_out(pairs))
    }

    /// [`Matching::decode_to_edges`] with two-pass correlated matching.
    pub fn decode_to_edges_correlated(
        &mut self,
        detection_events: &[usize],
    ) -> Result<Vec<(usize, Option<usize>)>, Error> {
        let (edges, _) = self
            .solver()?
            .decode_to_edges_correlated(&ascending(detection_events))?;
        Ok(edges_out(edges))
    }
}

impl Graph {
    /// PyMatching's `iter_dem_instructions_include_correlations` for one error. Returns the
    /// pairs of parts to [`correlate`].
    fn add_correlated_dem_error(
        &mut self,
        p: f64,
        targets: &[u64],
        shift: u64,
    ) -> Result<Vec<(usize, usize)>, Error> {
        const UNDETECTABLE: &str = "Encountered a decomposed error instruction with an \
             undetectable component (0 detectors). This is not supported.";
        if p > 0.5 {
            return Err(Error::Unsupported(
                "Errors with probability greater than 0.5 are not supported with \
                 correlations enabled"
                    .to_string(),
            ));
        }
        if p == 0.0 {
            return Ok(Vec::new());
        }
        // Parts as (node1, node2, observables), node1 <= node2, node2 = BOUNDARY if alone.
        let mut parts: Vec<(usize, usize, Vec<usize>)> = vec![(BOUNDARY, BOUNDARY, Vec::new())];
        let mut count = 0;
        let mut has_separator = false;
        for &t in targets {
            let part = parts.last_mut().unwrap();
            if t == SEPARATOR {
                has_separator = true;
                if count == 0 {
                    return Err(Error::Unsupported(UNDETECTABLE.to_string()));
                }
                parts.push((BOUNDARY, BOUNDARY, Vec::new()));
                count = 0;
            } else if t & OBSERVABLE_BIT != 0 {
                part.2.push((t & !OBSERVABLE_BIT) as usize);
            } else {
                let d = (t + shift) as usize;
                count += 1;
                match count {
                    1 => part.0 = d,
                    2 if part.0 <= d => part.1 = d,
                    2 => {
                        part.1 = part.0;
                        part.0 = d;
                    }
                    _ => {
                        return Err(Error::Unsupported(
                            "Encountered an undecomposed error instruction with 3 or mode \
                             detectors. This is not supported when using `enable_correlations=True`. \
                             Did you forget to set `decompose_errors=True` when converting the stim \
                             circuit to a detector error model?"
                                .to_string(),
                        ));
                    }
                }
            }
        }
        if count == 0 {
            if has_separator {
                return Err(Error::Unsupported(UNDETECTABLE.to_string()));
            }
            return Ok(Vec::new()); // undetectable error
        }
        for (u, v, obs) in &parts {
            if *v == BOUNDARY {
                self.add_dem_error(p, &[*u], obs)?;
            } else {
                self.add_dem_error(p, &[*u, *v], obs)?;
            }
        }
        Ok(parts.into_iter().map(|(u, v, _)| (u, v)).collect())
    }

    /// PyMatching's `populate_implied_edge_weights`.
    fn populate_implied_weights(&mut self, joint: &JointProbabilities) {
        for e in &mut self.edges {
            let key = (e.u.min(e.v), e.u.max(e.v));
            let Some(row) = joint.get(&key) else { continue };
            let marginal = row[&key];
            if marginal == 0.0 {
                continue;
            }
            for (&other, &pj) in row {
                if other != key {
                    e.implied.push((other.0, other.1, pj / marginal));
                }
            }
        }
    }

    /// Merging errors just below probability 0.5 can round their weight, almost 0, to a tiny
    /// negative number. No error of a correlated model is above 0.5, so 0 is closer to the
    /// truth. PyMatching refuses such a model (its issue 196) when a reweighting rule meets
    /// the edge; only those edges are changed, to keep its results everywhere else.
    fn clear_rounded_weights(&mut self) {
        if self.edges.iter().all(|e| e.weight >= 0.0) {
            return;
        }
        let rules = self.edges.iter().flat_map(|e| &e.implied);
        let reweighted: Vec<usize> = rules
            .filter(|&&(_, _, q)| implied_weight(q, 1.0) > 0.0)
            .filter_map(|&(u, v, _)| self.index.get(&(u, v)).copied())
            .collect();
        for k in reweighted {
            self.edges[k].weight = self.edges[k].weight.max(0.0);
        }
    }

    fn add_dem_error(&mut self, p: f64, dets: &[usize], obs: &[usize]) -> Result<(), Error> {
        let w = ((1.0 - p) / p).ln();
        match dets.len() {
            1 => self.add(
                dets[0],
                BOUNDARY,
                obs,
                w,
                Some(p),
                MergeStrategy::Independent,
            ),
            2 => self.add(
                dets[0],
                dets[1],
                obs,
                w,
                Some(p),
                MergeStrategy::Independent,
            ),
            0 => Ok(()),
            _ => {
                self.ignored_hyperedges += 1;
                Ok(())
            }
        }
    }

    fn add(
        &mut self,
        u: usize,
        v: usize,
        observables: &[usize],
        weight: f64,
        probability: Option<f64>,
        merge: MergeStrategy,
    ) -> Result<(), Error> {
        let name = || edge_name(u, v);
        if u > MAX_NODE_INDEX || (v != BOUNDARY && v > MAX_NODE_INDEX) {
            return Err(Error::model(format!(
                "Edge {} has a node past the largest supported index {MAX_NODE_INDEX}.",
                name()
            )));
        }
        if weight.is_nan() {
            return Err(Error::model(format!("Edge {} has weight NaN.", name())));
        }
        if probability.is_some_and(|p| !valid_probability(p)) {
            return Err(Error::model(format!(
                "Edge {} has error probability {}, not between 0 and 1.",
                name(),
                probability.unwrap()
            )));
        }
        if weight.abs() > MAX_EDGE_WEIGHT {
            return Err(Error::model(format!(
                "Weight {weight} of edge {} exceeds maximum edge weight {MAX_EDGE_WEIGHT} \
                 and has not been added to the matching graph.",
                name()
            )));
        }
        let p = probability.unwrap_or(-1.0);
        let top = if v == BOUNDARY { u } else { u.max(v) };
        self.num_nodes = self.num_nodes.max(top + 1);
        let key = if v == BOUNDARY {
            (u, v)
        } else {
            (u.min(v), u.max(v))
        };
        let Some(&i) = self.index.get(&key) else {
            if self.edges.len() >= MAX_EDGES {
                return Err(Error::model(format!(
                    "The graph has more than the {MAX_EDGES} edges supported."
                )));
            }
            self.index.insert(key, self.edges.len());
            self.edges.push(UserEdge {
                u,
                v,
                observables: observables.to_vec(),
                weight,
                probability: p,
                implied: Vec::new(),
            });
            self.count_observables(observables);
            return Ok(());
        };
        let e = &mut self.edges[i];
        match merge {
            MergeStrategy::Disallow => Err(Error::model(format!(
                "Edge {} already exists in the graph. Parallel edges not permitted with the \
                 provided `disallow` `merge_strategy`. Please provide a different `merge_strategy`.",
                edge_name(e.u, e.v)
            ))),
            MergeStrategy::KeepOriginal => Ok(()),
            MergeStrategy::SmallestWeight if weight >= e.weight => Ok(()),
            MergeStrategy::SmallestWeight | MergeStrategy::Replace => {
                e.weight = weight;
                e.probability = p;
                e.observables = observables.to_vec();
                // PyMatching forgets this, and then drops the new observables from
                // its predictions.
                self.count_observables(observables);
                Ok(())
            }
            MergeStrategy::Independent => {
                e.weight = merge_weights(weight, e.weight);
                e.probability = if valid_probability(e.probability) && valid_probability(p) {
                    bernoulli_xor(p, e.probability)
                } else {
                    -1.0
                };
                Ok(())
            }
        }
    }

    fn count_observables(&mut self, observables: &[usize]) {
        if let Some(&k) = observables.iter().max() {
            self.num_observables = self.num_observables.max(k.saturating_add(1));
        }
    }
}

/// What loading a model takes, found without expanding its `repeat` blocks (saturating).
#[derive(Default)]
struct Size {
    /// One per instruction and per target of an error, and one per iteration of a block on
    /// top of its body, so that empty or nested blocks still cost their iterations.
    steps: u128,
    /// Pairs of parts of one error, repeated ones too.
    pairs: u128,
    /// One past the largest detector, shifts applied.
    detectors: u128,
    shift: u128,
}

impl Size {
    /// Fails on blocks nested too deep, which a `Dem` built in code can have. `depth` is
    /// the number of blocks around `dem`.
    fn of(dem: &Dem, depth: usize) -> Result<Size, Error> {
        if depth > MAX_BLOCK_DEPTH {
            return Err(Error::model(too_deep()));
        }
        let mut s = Size::default();
        for inst in &dem.instructions {
            s.steps = s.steps.saturating_add(1);
            match inst {
                DemInstruction::Error { targets, .. } => {
                    s.steps = s.steps.saturating_add(targets.len() as u128);
                    let parts = 1 + targets.iter().filter(|&&t| t == SEPARATOR).count() as u128;
                    s.pairs = s.pairs.saturating_add(parts * parts);
                    // Observables and separators have the top bit set.
                    for &t in targets.iter().filter(|&&t| t & OBSERVABLE_BIT == 0) {
                        s.see(t as u128 + 1);
                    }
                }
                DemInstruction::Detector { target, .. } => s.see(*target as u128 + 1),
                DemInstruction::LogicalObservable { .. } => {}
                DemInstruction::ShiftDetectors { shift, .. } => {
                    s.shift = s.shift.saturating_add(*shift as u128);
                }
                DemInstruction::Repeat { count, body, .. } => {
                    let (n, b) = (*count as u128, Size::of(body, depth + 1)?);
                    let times = |x: u128| n.saturating_mul(x);
                    s.steps = s.steps.saturating_add(times(b.steps.saturating_add(1)));
                    s.pairs = s.pairs.saturating_add(times(b.pairs));
                    if n > 0 && b.detectors > 0 {
                        s.see((n - 1).saturating_mul(b.shift).saturating_add(b.detectors));
                    }
                    s.shift = s.shift.saturating_add(times(b.shift));
                }
            }
        }
        Ok(s)
    }

    /// Counts a detector, given as one past its index, after the current shift.
    fn see(&mut self, detectors: u128) {
        self.detectors = self.detectors.max(self.shift.saturating_add(detectors));
    }
}

fn too_many_pairs() -> Error {
    Error::model(format!(
        "The model has too many correlated edges: more than {MAX_CORRELATED_PAIRS} pairs, \
         or {MAX_LOAD_STEPS} counting repeated ones."
    ))
}

fn too_deep() -> String {
    format!("`repeat` blocks are nested more than {MAX_BLOCK_DEPTH} deep.")
}

/// Builds a graph from a detector error model, instruction by instruction.
struct DemLoader {
    graph: Graph,
    joint: JointProbabilities,
    /// Entries of `joint`.
    joint_pairs: usize,
    correlations: bool,
    num_detectors: u64,
    num_observables: u64,
    shift: u64,
    dets: Vec<usize>,
    obs: Vec<usize>,
}

impl DemLoader {
    /// The node of detector target `t`, after the current shift: `load_dem` has checked
    /// that it is at most [`MAX_NODE_INDEX`].
    fn detector(&mut self, t: u64) -> usize {
        let d = t + self.shift;
        self.num_detectors = self.num_detectors.max(d + 1);
        d as usize
    }

    fn observable(&mut self, t: u64) -> usize {
        let k = t & !OBSERVABLE_BIT;
        self.num_observables = self.num_observables.max(k + 1);
        k as usize
    }

    fn walk(&mut self, dem: &Dem) -> Result<(), Error> {
        for inst in &dem.instructions {
            match inst {
                DemInstruction::Error {
                    probability: p,
                    targets,
                    ..
                } => self.error(*p, targets)?,
                DemInstruction::Detector { target, .. } => {
                    self.detector(*target);
                }
                DemInstruction::LogicalObservable { target, .. } => {
                    self.observable(*target);
                }
                DemInstruction::ShiftDetectors { shift, .. } => {
                    self.shift = self.shift.checked_add(*shift).ok_or_else(|| {
                        Error::model("The detector shift overflows a 64-bit integer.")
                    })?;
                }
                DemInstruction::Repeat { count, body, .. } => {
                    for _ in 0..*count {
                        self.walk(body)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Records that an error of probability `p` flips all of `parts` together.
    fn correlate(&mut self, p: f64, parts: &[(usize, usize)]) -> Result<(), Error> {
        let mut add = |a, b| {
            let q = match self.joint.entry(a).or_default().entry(b) {
                Entry::Occupied(e) => e.into_mut(),
                Entry::Vacant(e) => {
                    self.joint_pairs += 1;
                    e.insert(0.0)
                }
            };
            *q = bernoulli_xor(*q, p);
            self.joint_pairs <= MAX_CORRELATED_PAIRS
        };
        let mut fits = true;
        for (k, &a) in parts.iter().enumerate() {
            for &b in &parts[k + 1..] {
                fits = fits && add(a, b) && add(b, a);
                if !fits {
                    break;
                }
            }
        }
        for &a in parts {
            fits = fits && add(a, a);
        }
        if !fits {
            return Err(too_many_pairs());
        }
        Ok(())
    }

    fn error(&mut self, p: f64, targets: &[u64]) -> Result<(), Error> {
        if !valid_probability(p) {
            return Err(Error::model(format!(
                "Error probability {p} is not between 0 and 1."
            )));
        }
        if self.correlations {
            // Counts the detectors and observables; the graph applies the
            // shift itself.
            for &t in targets {
                if t == SEPARATOR {
                } else if t & OBSERVABLE_BIT != 0 {
                    self.observable(t);
                } else {
                    self.detector(t);
                }
            }
            let parts = self
                .graph
                .add_correlated_dem_error(p, targets, self.shift)?;
            return self.correlate(p, &parts);
        }
        for &t in targets {
            if t == SEPARATOR {
                if p > 0.0 {
                    self.graph.add_dem_error(p, &self.dets, &self.obs)?;
                    self.dets.clear();
                    self.obs.clear();
                }
            } else if t & OBSERVABLE_BIT != 0 {
                let k = self.observable(t);
                self.obs.push(k);
            } else {
                let d = self.detector(t);
                self.dets.push(d);
            }
        }
        if p > 0.0 {
            self.graph.add_dem_error(p, &self.dets, &self.obs)?;
        }
        self.dets.clear();
        self.obs.clear();
        Ok(())
    }
}

/// The events in ascending order, the order PyMatching decodes them in (its syndromes
/// are dense arrays). Ties between equally good matchings are broken by that order, so
/// sorting makes the answer independent of the order the caller gives them in.
fn ascending(events: &[usize]) -> std::borrow::Cow<'_, [usize]> {
    if events.is_sorted() {
        std::borrow::Cow::Borrowed(events)
    } else {
        let mut v = events.to_vec();
        v.sort_unstable();
        std::borrow::Cow::Owned(v)
    }
}

fn edges_out(edges: Vec<(u32, u32)>) -> Vec<(usize, Option<usize>)> {
    edges
        .into_iter()
        .map(|(u, v)| (u as usize, (v != NONE).then_some(v as usize)))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DemInstruction::{Error, ShiftDetectors};

    fn data(weight: f64, probability: Option<f64>, observables: &[usize]) -> EdgeData<'_> {
        EdgeData {
            weight,
            probability,
            observables,
        }
    }

    fn err(p: f64, targets: &[u64]) -> DemInstruction {
        Error {
            probability: p,
            targets: targets.to_vec(),
            tag: String::new(),
        }
    }

    #[test]
    fn types_can_cross_threads() {
        fn check<T: Send + Sync + 'static>() {}
        check::<Matching>();
        check::<Dem>();
        check::<crate::Error>();
    }

    #[test]
    fn repetition_line_matches_to_the_nearer_side() {
        // B -1- 0 -1- 1 -1- 2 -1- 3 -1- B, observable on the left boundary edge.
        let mut m = Matching::new();
        m.add_boundary_edge(0, &[0], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        for i in 0..3 {
            m.add_edge(i, i + 1, &[], 1.0, None, MergeStrategy::Disallow)
                .unwrap();
        }
        m.add_boundary_edge(3, &[], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        assert_eq!(m.decode_with_weight(&[]).unwrap(), (0, 0.0));
        assert_eq!(m.decode_with_weight(&[0]).unwrap(), (1, 1.0));
        assert_eq!(m.decode_with_weight(&[3]).unwrap(), (0, 1.0));
        assert_eq!(m.decode_with_weight(&[1, 2]).unwrap(), (0, 1.0));
        assert_eq!(m.decode_with_weight(&[0, 3]).unwrap(), (1, 2.0));
        assert_eq!(m.decode_with_weight(&[1]).unwrap(), (1, 2.0));
        assert_eq!(m.decode_with_weight(&[0, 1, 2, 3]).unwrap(), (0, 2.0)); // 0-1 and 2-3
    }

    #[test]
    fn failed_decodes_do_not_use_up_memory() {
        let mut m = Matching::new();
        m.add_edge(0, 1, &[0], 1.0, None, MergeStrategy::SmallestWeight)
            .unwrap();
        for _ in 0..100 {
            assert_eq!(m.decode(&[0]), Err(crate::Error::NoPerfectMatching));
            let s = m.solver.as_ref().unwrap();
            assert_eq!((s.radii.len(), s.regions.len(), s.alts.len()), (1, 0, 0));
            assert_eq!(m.decode(&[0, 1]), Ok(1));
        }
    }

    #[test]
    fn errors_leave_the_decoder_usable() {
        let mut m = Matching::new();
        m.add_edge(0, 1, &[0], 2.0, None, MergeStrategy::Disallow)
            .unwrap();
        m.add_edge(1, 2, &[], 3.0, None, MergeStrategy::Disallow)
            .unwrap();
        assert_eq!(m.decode(&[0]), Err(crate::Error::NoPerfectMatching));
        let syndrome = |e| matches!(e, Err(crate::Error::InvalidSyndrome(m)) if m.contains("does not correspond") || m.contains("more than once"));
        assert!(syndrome(m.decode(&[5])));
        assert!(syndrome(m.decode(&[1, 1])));
        assert_eq!(m.decode_with_weight(&[0, 2]).unwrap(), (1, 5.0));
        assert!(
            m.add_edge(1, 0, &[], 1.0, None, MergeStrategy::Disallow)
                .unwrap_err()
                .to_string()
                .contains("already exists")
        );
        assert!(
            m.add_edge(0, 2, &[], 2e7, None, MergeStrategy::Disallow)
                .is_err()
        );
        assert_eq!(m.num_edges(), 2);
    }

    #[test]
    fn dem_shifts_and_hyperedges() {
        let dem = Dem {
            instructions: vec![
                err(0.1, &[0, 1]),
                ShiftDetectors {
                    coords: vec![],
                    shift: 1,
                    tag: String::new(),
                },
                err(0.1, &[0, 1 | OBSERVABLE_BIT]), // D1 L1
                err(0.1, &[0, 1, 2]),               // D1 D2 D3: ignored
                err(0.2, &[1, SEPARATOR, 0, 2]),    // D2 ^ D1 D3
                err(0.0, &[1]),                     // p = 0: ignored
            ],
        };
        let m = Matching::from_dem(&dem).unwrap();
        assert_eq!((m.num_nodes(), m.num_observables()), (4, 2));
        assert_eq!(m.ignored_hyperedges(), 1);
        assert_eq!(m.num_edges(), 4); // (0,1), (1,B), (2,B), (1,3)
        let w = |p: f64| ((1.0 - p) / p).ln();
        assert_eq!(m.edge(0, Some(1)), Some(data(w(0.1), Some(0.1), &[])));
        assert_eq!(m.edge(1, None), Some(data(w(0.1), Some(0.1), &[1])));
        assert_eq!(m.edge(2, None), Some(data(w(0.2), Some(0.2), &[])));
        assert_eq!(m.edge(3, Some(1)), Some(data(w(0.2), Some(0.2), &[])));
        let all: Vec<_> = m.edges().map(|(u, v, _)| (u, v)).collect();
        assert_eq!(all, [(0, Some(1)), (1, None), (2, None), (1, Some(3))]);
        assert_eq!(m.edge(0, None), None);
    }

    #[test]
    fn replaced_edges_keep_their_new_observables() {
        // PyMatching 2.4 reports num_fault_ids = 1 here and drops L1 from the prediction.
        let mut m = Matching::new();
        m.add_edge(0, 1, &[0], 4.0, None, MergeStrategy::Disallow)
            .unwrap();
        m.add_edge(1, 0, &[1], 2.0, None, MergeStrategy::SmallestWeight)
            .unwrap();
        assert_eq!(m.num_observables(), 2);
        assert_eq!(m.decode_with_weight(&[0, 1]).unwrap(), (0b10, 2.0));
    }

    #[test]
    fn clones_share_the_graph_until_one_changes_it() {
        let mut a = Matching::new();
        a.add_boundary_edge(0, &[0], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        a.add_edge(0, 1, &[], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        a.prepare().unwrap();
        let mut b = a.clone();
        assert!(Arc::ptr_eq(&a.graph, &b.graph));
        let mut c = a.clone();
        c.add_edge(1, 2, &[], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        assert_eq!((c.num_edges(), a.num_edges()), (3, 2));
        // A clone decodes on its own state.
        assert_eq!(b.decode_with_weight(&[1]).unwrap(), (1, 2.0));
        assert_eq!(a.decode_with_weight(&[0]).unwrap(), (1, 1.0));
        // Changing the clone copies the graph and leaves the original as it was.
        b.add_boundary_edge(1, &[], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        b.set_boundary_nodes(&[5]);
        assert!(!Arc::ptr_eq(&a.graph, &b.graph));
        assert_eq!(b.decode_with_weight(&[1]).unwrap(), (0, 1.0));
        assert_eq!(a.decode_with_weight(&[1]).unwrap(), (1, 2.0));
        assert_eq!((a.num_edges(), a.num_nodes()), (2, 2));
        assert_eq!((b.num_edges(), b.num_nodes()), (3, 6));
    }

    #[test]
    fn merge_weights_of_independent_errors() {
        let w = |p: f64| ((1.0 - p) / p).ln();
        let (p, q) = (0.1, 0.2);
        let merged = merge_weights(w(p), w(q));
        let pq = p * (1.0 - q) + q * (1.0 - p);
        assert!((merged - w(pq)).abs() < 1e-12);
        let mut m = Matching::new();
        m.add_edge(0, 1, &[0], w(p), Some(p), MergeStrategy::Independent)
            .unwrap();
        m.add_edge(1, 0, &[1], w(q), Some(q), MergeStrategy::Independent)
            .unwrap();
        assert_eq!(
            m.edge(1, Some(0)),
            Some(data(merge_weights(w(q), w(p)), Some(pq), &[0]))
        );
        m.add_edge(0, 1, &[], 1.0, None, MergeStrategy::Independent)
            .unwrap();
        assert_eq!(m.edge(0, Some(1)).unwrap().probability, None); // unknown once one side is unknown
        assert!((merge_weights(2.0, -2.0) + merge_weights(2.0, 2.0)).abs() < 1e-12);
    }
}
