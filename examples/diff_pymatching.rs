//! The Rust side of `fuzz/diff_pymatching.py`: reads one case per line (JSON) on stdin,
//! decodes every shot, and writes one result per line on stdout. The Python side builds
//! the same case in PyMatching and compares.
//!
//! A case is a detector error model in Stim's text or a graph built edge by edge, plus
//! shots (lists of detection events). For each shot: the prediction and weight, the
//! solution's edges and matched pairs, and with correlations the correlated prediction, weight and edges;
//! or the error message.

use rust_matching::{Dem, Matching, MergeStrategy};
use serde_json::{Value, json};
use std::io::{BufRead, Write};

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

fn usizes(v: &Value) -> Vec<usize> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap() as usize)
        .collect()
}

fn edges(e: Vec<(usize, Option<usize>)>) -> Value {
    json!(
        e.iter()
            .map(|&(u, v)| [u as i64, v.map_or(-1, |v| v as i64)])
            .collect::<Vec<_>>()
    )
}

/// Builds the decoder; on failure the error message.
fn build(case: &Value) -> Result<(Matching, Vec<String>), rust_matching::Error> {
    let mut op_errors = Vec::new();
    let m = match case["kind"].as_str().unwrap() {
        "dem" => {
            let dem: Dem = case["text"].as_str().unwrap().parse()?;
            if case["correlations"].as_bool().unwrap() {
                Matching::from_dem_with_correlations(&dem)?
            } else {
                Matching::from_dem(&dem)?
            }
        }
        "graph" => {
            let mut m = Matching::new();
            for op in case["ops"].as_array().unwrap() {
                let obs = usizes(&op["observables"]);
                let w = op["weight"].as_f64().unwrap();
                let p = op["probability"].as_f64().filter(|&p| p >= 0.0);
                let s = strategy(op["strategy"].as_str().unwrap());
                let u = op["u"].as_u64().unwrap() as usize;
                let r = if op["kind"] == "boundary" {
                    m.add_boundary_edge(u, &obs, w, p, s)
                } else {
                    m.add_edge(u, op["v"].as_u64().unwrap() as usize, &obs, w, p, s)
                };
                op_errors.push(r.err().map(|e| e.to_string()).unwrap_or_default());
            }
            let boundary = usizes(&case["boundary"]);
            if !boundary.is_empty() {
                m.set_boundary_nodes(&boundary);
            }
            m
        }
        other => panic!("unknown case kind {other}"),
    };
    Ok((m, op_errors))
}

fn run(case: &Value) -> Value {
    let (mut m, op_errors) = match build(case) {
        Ok(x) => x,
        Err(e) => return json!({ "build_error": e.to_string() }),
    };
    let correlated = m.has_correlations();
    let shots: Vec<Value> = case["shots"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            let events = usizes(s);
            let pairs = m
                .decode_to_matched_pairs(&events)
                .map_or_else(|e| json!(e.to_string()), edges);
            if m.num_observables() > 64 {
                let mut out = match m.decode_to_observables_with_weight(&events) {
                    Ok((obs, w)) => json!({ "obs": obs, "weight": w }),
                    Err(e) => return json!({ "error": e.to_string() }),
                };
                out["edges"] = m
                    .decode_to_edges(&events)
                    .map_or_else(|e| json!(e.to_string()), edges);
                if correlated {
                    let (obs, w) = m
                        .decode_to_observables_correlated_with_weight(&events)
                        .unwrap();
                    out["cobs"] = json!(obs);
                    out["cweight"] = json!(w);
                    out["cedges"] = edges(m.decode_to_edges_correlated(&events).unwrap());
                }
                out["pairs"] = pairs;
                return out;
            }
            let mut out = match m.decode_with_weight(&events) {
                Ok((obs, w)) => json!({ "obs": obs, "weight": w, "pairs": pairs }),
                Err(e) => return json!({ "error": e.to_string() }),
            };
            out["edges"] = m
                .decode_to_edges(&events)
                .map_or_else(|e| json!(e.to_string()), edges);
            if correlated {
                let (obs, w) = m.decode_correlated_with_weight(&events).unwrap();
                out["cobs"] = json!(obs);
                out["cweight"] = json!(w);
                out["cedges"] = edges(m.decode_to_edges_correlated(&events).unwrap());
            }
            out
        })
        .collect();
    json!({
        "build_error": null,
        "op_errors": op_errors,
        "num_nodes": m.num_nodes(),
        "num_observables": m.num_observables(),
        "shots": shots,
    })
}

fn main() {
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    for line in std::io::stdin().lock().lines() {
        let case: Value = serde_json::from_str(&line.unwrap()).unwrap();
        writeln!(out, "{}", run(&case)).unwrap();
        out.flush().unwrap();
    }
}
