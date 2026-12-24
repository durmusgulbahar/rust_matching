//! A graph as bytes, to save it or send it to another process (Python's pickle).

use crate::{BOUNDARY, Error, Graph, MAX_EDGE_WEIGHT, MAX_EDGES, MAX_NODE_INDEX};
use crate::{Matching, UserEdge, valid_probability};
use std::sync::Arc;

/// Starts the bytes; the digit is the version of the format.
const MAGIC: &[u8; 8] = b"rmatch 1";

impl Matching {
    /// The graph as bytes, for [`Matching::from_bytes`]: edges, observables, boundary nodes,
    /// correlations and the reweighting strength. The decoder itself is not included: it is
    /// built again at the first decode. The format may change between versions.
    ///
    /// ```
    /// use rust_matching::{Dem, Matching};
    ///
    /// let dem: Dem = "error(0.1) D0 D1 L0\nerror(0.1) D1".parse().unwrap();
    /// let mut m = Matching::from_dem(&dem).unwrap();
    /// let mut copy = Matching::from_bytes(&m.to_bytes()).unwrap();
    /// assert_eq!(copy.decode(&[0]), m.decode(&[0]));
    /// ```
    pub fn to_bytes(&self) -> Vec<u8> {
        let g = &self.graph;
        let mut out = MAGIC.to_vec();
        let mut put = |x: u64| out.extend(x.to_le_bytes());
        put(self.reweighting_strength.to_bits());
        put(g.correlations as u64);
        put(g.loaded_without_correlations as u64);
        for n in [g.num_nodes, g.num_observables, g.ignored_hyperedges] {
            put(n as u64);
        }
        put(g.boundary.len() as u64);
        g.boundary.iter().for_each(|&n| put(n as u64));
        put(g.edges.len() as u64);
        for e in &g.edges {
            // `BOUNDARY` is the largest index on any platform.
            let node = |n: usize| if n == BOUNDARY { u64::MAX } else { n as u64 };
            put(node(e.u));
            put(node(e.v));
            put(e.weight.to_bits());
            put(e.probability.to_bits());
            put(e.observables.len() as u64);
            e.observables.iter().for_each(|&k| put(k as u64));
            put(e.implied.len() as u64);
            for &(u, v, q) in &e.implied {
                put(node(u));
                put(node(v));
                put(q.to_bits());
            }
        }
        out
    }

    /// The graph written by [`Matching::to_bytes`]. Bytes that don't hold a valid graph are
    /// an error.
    pub fn from_bytes(bytes: &[u8]) -> Result<Matching, Error> {
        read(bytes).ok_or_else(|| Error::model("These bytes are not a graph saved by to_bytes."))
    }
}

/// Reads numbers from the front; `None` past the end.
struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn u64(&mut self) -> Option<u64> {
        let (x, rest) = self.0.split_first_chunk()?;
        self.0 = rest;
        Some(u64::from_le_bytes(*x))
    }

    fn f64(&mut self) -> Option<f64> {
        self.u64().map(f64::from_bits)
    }

    fn flag(&mut self) -> Option<bool> {
        self.u64().filter(|&x| x <= 1).map(|x| x == 1)
    }

    fn index(&mut self, limit: usize) -> Option<usize> {
        let x = usize::try_from(self.u64()?).ok()?;
        (x < limit).then_some(x)
    }

    fn node_or_boundary(&mut self, limit: usize) -> Option<usize> {
        if self.0.starts_with(&[0xff; 8]) {
            self.u64()?;
            return Some(BOUNDARY);
        }
        self.index(limit)
    }

    /// The length of a list whose items take `item` numbers: never more than are left, so
    /// that a wrong length can't reserve memory.
    fn len(&mut self, item: usize) -> Option<usize> {
        let n = usize::try_from(self.u64()?).ok()?;
        (n <= self.0.len() / (8 * item)).then_some(n)
    }
}

fn read(bytes: &[u8]) -> Option<Matching> {
    let mut r = Reader(bytes.strip_prefix(MAGIC)?);
    let strength = r.f64()?;
    let mut g = Graph {
        correlations: r.flag()?,
        loaded_without_correlations: r.flag()?,
        num_nodes: r.index(MAX_NODE_INDEX + 2)?,
        num_observables: r.index(usize::MAX)?,
        ignored_hyperedges: r.index(usize::MAX)?,
        ..Graph::default()
    };
    let nodes = g.num_nodes;
    for _ in 0..r.len(1)? {
        g.boundary.insert(r.index(nodes)?);
    }
    let edges = r.len(6)?;
    if edges > MAX_EDGES {
        return None;
    }
    for i in 0..edges {
        let (u, v) = (r.index(nodes)?, r.node_or_boundary(nodes)?);
        let (weight, probability) = (r.f64()?, r.f64()?);
        let known = valid_probability(probability) || probability == -1.0;
        if weight.is_nan() || weight.abs() > MAX_EDGE_WEIGHT || !known {
            return None;
        }
        let observables = (0..r.len(1)?)
            .map(|_| r.index(g.num_observables))
            .collect::<Option<Vec<_>>>()?;
        let implied = (0..r.len(3)?)
            .map(|_| {
                let rule = (r.index(nodes)?, r.node_or_boundary(nodes)?, r.f64()?);
                (rule.2 >= 0.0).then_some(rule)
            })
            .collect::<Option<Vec<_>>>()?;
        if g.index.insert((u.min(v), u.max(v)), i).is_some() {
            return None;
        }
        g.edges.push(UserEdge {
            u,
            v,
            observables,
            weight,
            probability,
            implied,
        });
    }
    let mut m = Matching {
        graph: Arc::new(g),
        ..Matching::default()
    };
    m.set_reweighting_strength(strength).ok()?;
    r.0.is_empty().then_some(m)
}
