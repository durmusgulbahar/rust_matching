//! Graphs built edge by edge with any weights, probabilities, observables, merge
//! strategies and boundary nodes, then decoded.
#![no_main]
use libfuzzer_sys::arbitrary::{self, Arbitrary};
use libfuzzer_sys::fuzz_target;
use rust_matching::{Matching, MergeStrategy};

mod common;

#[derive(Arbitrary, Debug)]
enum Weight {
    Small(i8),
    Any(f64),
}

#[derive(Arbitrary, Debug)]
struct Op {
    u: u8,
    v: Option<u8>,
    big_node: Option<u64>,
    weight: Weight,
    probability: Option<f64>,
    observables: Vec<u8>,
    strategy: u8,
}

fuzz_target!(|input: (Vec<Op>, Vec<u8>, Vec<u8>)| {
    let (ops, boundary, events) = input;
    let mut m = Matching::new();
    for op in &ops {
        let w = match op.weight {
            Weight::Small(w) => w as f64,
            Weight::Any(w) => w,
        };
        let obs: Vec<usize> = op.observables.iter().map(|&o| o as usize).collect();
        let s = [
            MergeStrategy::Disallow,
            MergeStrategy::Independent,
            MergeStrategy::SmallestWeight,
            MergeStrategy::KeepOriginal,
            MergeStrategy::Replace,
        ][op.strategy as usize % 5];
        let u = op.u as usize;
        // Rarely, a huge index: it must be refused or, if within the limit, skipped below.
        let v = op
            .big_node
            .map_or(op.v.map(|v| v as usize), |b| Some(b as usize));
        let _ = match v {
            Some(v) => m.add_edge(u, v, &obs, w, op.probability, s),
            None => m.add_boundary_edge(u, &obs, w, op.probability, s),
        };
    }
    let b: Vec<usize> = boundary.iter().map(|&x| x as usize).collect();
    if !b.is_empty() {
        m.set_boundary_nodes(&b);
    }
    let _ = m.num_detectors();
    common::decode_all(&mut m, &events);
});
