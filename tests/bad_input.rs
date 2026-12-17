//! Bad input: every case must return an error that says what is wrong, quickly, and
//! never panic, hang, run out of memory or decode to a silently wrong answer. Each case
//! runs on its own thread with a time limit, panics caught.

use rust_matching::{
    Dem, DemInstruction, MAX_EDGE_WEIGHT, MAX_NODE_INDEX, Matching, MergeStrategy,
};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::mpsc;
use std::time::Duration;

/// Runs `f` with a time limit; its error message, or a test failure.
fn error_of<T: std::fmt::Debug>(
    name: &str,
    f: impl FnOnce() -> Result<T, String> + Send + 'static,
) -> String {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let r = catch_unwind(AssertUnwindSafe(f)).map(|r| r.map(|v| format!("{v:?}")));
        let _ = tx.send(r);
    });
    match rx.recv_timeout(Duration::from_secs(10)) {
        Err(_) => panic!("{name}: no answer within 10 s"),
        Ok(Err(_)) => panic!("{name}: panicked"),
        Ok(Ok(Ok(v))) => panic!("{name}: accepted, gave {v}"),
        Ok(Ok(Err(e))) => e,
    }
}

fn expect(name: &str, message: &str, f: impl FnOnce() -> Result<(), String> + Send + 'static) {
    let e = error_of(name, f);
    assert!(e.contains(message), "{name}: error {e:?} lacks {message:?}");
}

fn edge(u: usize, v: usize, w: f64, p: Option<f64>) -> Result<(), String> {
    Matching::new().add_edge(u, v, &[0], w, p, MergeStrategy::Disallow)
}

#[test]
fn bad_edges_are_refused() {
    expect("NaN weight", "weight NaN", || edge(0, 1, f64::NAN, None));
    expect("infinite weight", "exceeds maximum edge weight", || {
        edge(0, 1, f64::INFINITY, None)
    });
    expect("heavy weight", "exceeds maximum edge weight", || {
        edge(0, 1, -MAX_EDGE_WEIGHT - 1.0, None)
    });
    for p in [f64::NAN, -0.5, 2.0, f64::INFINITY] {
        expect(
            &format!("probability {p}"),
            "not between 0 and 1",
            move || edge(0, 1, 1.0, Some(p)),
        );
    }
    for v in [MAX_NODE_INDEX + 1, 1 << 40, usize::MAX] {
        expect(&format!("node {v}"), "largest supported index", move || {
            edge(0, v, 1.0, None)
        });
        expect(
            &format!("node {v} first"),
            "largest supported index",
            move || edge(v, 0, 1.0, None),
        );
        expect(
            &format!("boundary edge at {v}"),
            "largest supported index",
            move || Matching::new().add_boundary_edge(v, &[], 1.0, None, MergeStrategy::Disallow),
        );
    }
    expect("parallel edge", "already exists", || {
        let mut m = Matching::new();
        m.add_edge(0, 1, &[], 1.0, None, MergeStrategy::Disallow)?;
        m.add_edge(1, 0, &[], 1.0, None, MergeStrategy::Disallow)
    });
    // A refused edge leaves the graph as it was.
    let mut m = Matching::new();
    m.add_edge(0, 1, &[0], 1.0, None, MergeStrategy::Disallow)
        .unwrap();
    assert!(
        m.add_edge(1, 2, &[], f64::NAN, None, MergeStrategy::Disallow)
            .is_err()
    );
    assert!(
        m.add_edge(1, usize::MAX, &[], 1.0, None, MergeStrategy::Disallow)
            .is_err()
    );
    assert_eq!((m.num_edges(), m.num_nodes()), (1, 2));
    assert_eq!(m.decode_with_weight(&[0, 1]).unwrap(), (1, 1.0));
}

#[test]
fn bad_graphs_fail_to_decode() {
    expect("65 observables", "more than 64", || {
        let mut m = Matching::new();
        m.add_edge(0, 1, &[64], 1.0, None, MergeStrategy::Disallow)?;
        m.decode(&[0, 1]).map(|_| ())
    });
    expect("observable usize::MAX", "more than 64", || {
        let mut m = Matching::new();
        m.add_edge(0, 1, &[usize::MAX], 1.0, None, MergeStrategy::Disallow)?;
        m.decode(&[0, 1]).map(|_| ())
    });
    expect(
        "boundary node past the limit",
        "largest supported index",
        || {
            let mut m = Matching::new();
            m.add_edge(0, 1, &[], 1.0, None, MergeStrategy::Disallow)?;
            m.set_boundary_nodes(&[usize::MAX]);
            m.decode(&[0, 1]).map(|_| ())
        },
    );
    expect("correlated decoding of a plain DEM", "", || {
        let dem: Dem = "error(0.1) D0 D1".parse()?;
        Matching::from_dem(&dem)?
            .decode_correlated(&[0, 1])
            .map(|_| ())
    });
}

#[test]
fn bad_syndromes_fail() {
    let mut m = Matching::new();
    m.add_edge(0, 1, &[], 1.0, None, MergeStrategy::Disallow)
        .unwrap();
    m.add_edge(2, 3, &[], 1.0, None, MergeStrategy::Disallow)
        .unwrap();
    let cases: [(&str, Vec<usize>, &str); 5] = [
        ("out of range", vec![0, 7], "does not correspond to a node"),
        (
            "past usize",
            vec![usize::MAX],
            "does not correspond to a node",
        ),
        ("repeated", vec![1, 1], "more than once"),
        ("repeated, unsorted", vec![1, 0, 1], "more than once"),
        ("odd component", vec![0, 2], "No perfect matching"),
    ];
    for (name, events, message) in cases {
        let mut mine = m.clone();
        let ev = events.clone();
        expect(name, message, move || mine.decode(&ev).map(|_| ()));
        let mut mine = m.clone();
        expect(name, message, move || {
            mine.decode_to_edges(&events).map(|_| ())
        });
    }
    // The decoder is still usable after every failure.
    assert_eq!(m.decode_with_weight(&[0, 1]).unwrap(), (0, 1.0));
    // An empty graph decodes an empty syndrome, and nothing else.
    assert_eq!(Matching::new().decode_with_weight(&[]).unwrap(), (0, 0.0));
    expect("empty graph", "does not correspond", || {
        Matching::new().decode(&[0]).map(|_| ())
    });
}

fn dem_struct(p: f64) -> Dem {
    Dem {
        instructions: vec![DemInstruction::Error {
            probability: p,
            targets: vec![0, 1],
            tag: String::new(),
        }],
    }
}

#[test]
fn bad_detector_error_models_are_refused() {
    // Built in code: probabilities are checked when loading.
    for p in [f64::NAN, -0.1, 1.5, f64::INFINITY] {
        expect(
            &format!("probability {p}"),
            "not between 0 and 1",
            move || Matching::from_dem(&dem_struct(p)).map(|_| ()),
        );
        expect(
            &format!("correlated, {p}"),
            "not between 0 and 1",
            move || Matching::from_dem_with_correlations(&dem_struct(p)).map(|_| ()),
        );
    }
    let load = |text: &'static str| {
        move || -> Result<(), String> {
            let dem: Dem = text.parse()?;
            Matching::from_dem(&dem).map(|_| ())
        }
    };
    let cases = [
        ("error(nan) D0", "not between 0 and 1"),
        ("error(inf) D0", "not between 0 and 1"),
        ("error(-0.1) D0", "not between 0 and 1"),
        ("error(1) D0", "exceeds maximum edge weight"),
        ("error D0", "one probability"),
        ("error(0.1, 0.2) D0", "one probability"),
        ("error(0.1 D0", "missing ')'"),
        ("error(abc) D0", "bad argument"),
        ("error(0.1) X0", "bad target"),
        ("error(0.1) D-1", "bad number"),
        ("error(0.1) D18446744073709551615", "bad number"),
        ("error(0.1) D9223372036854775808", "bad number"),
        ("error(0.1) L9223372036854775808", "bad number"),
        ("error(0.1) D1099511627776", "largest supported index"),
        (
            "shift_detectors 4294967295\nerror(0.1) D1",
            "largest supported index",
        ),
        (
            "shift_detectors 9223372036854775807\nshift_detectors 9223372036854775807\n\
             shift_detectors 9\nerror(0.1) D0",
            "overflows",
        ),
        ("repeat 1000000000000 {\nerror(0.1) D0\n}", "expands to"),
        (
            "repeat 100000 {\nrepeat 100000 {\nerror(0.1) D0\n}\n}",
            "expands to",
        ),
        ("repeat 2 {\nerror(0.1) D0", "not closed"),
        ("}", "}"),
        ("detector L0", "D target"),
        ("logical_observable D0", "L target"),
        ("frobnicate D0", "unknown instruction"),
        ("error[unclosed(0.1) D0", "wasn't closed"),
        ("\u{0}\u{1}\u{ff}", "unknown instruction"),
    ];
    for (text, message) in cases {
        expect(text, message, load(text));
    }
    // Errors that are fine: probability 0 adds nothing, an empty model has no nodes, a
    // repeat 0 block does nothing.
    for text in ["error(0) D0 D1", "", "repeat 0 {\nerror(0.1) D0\n}"] {
        let m = Matching::from_dem(&text.parse().unwrap()).unwrap();
        assert_eq!(m.num_edges(), 0, "{text:?}");
    }
}
