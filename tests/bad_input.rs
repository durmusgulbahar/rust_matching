//! Bad input: every case must return an error that says what is wrong, quickly, and
//! never panic, hang, run out of memory or decode to a silently wrong answer. Each case
//! runs on its own thread with a time limit, panics caught.

use rust_matching::{
    Dem, DemInstruction, Error, MAX_EDGE_WEIGHT, MAX_NODE_INDEX, Matching, MergeStrategy,
};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::mpsc;
use std::time::Duration;

/// Runs `f` with a time limit; its error message, or a test failure.
fn error_of<T: std::fmt::Debug>(
    name: &str,
    f: impl FnOnce() -> Result<T, Error> + Send + 'static,
) -> Error {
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

fn expect(name: &str, message: &str, f: impl FnOnce() -> Result<(), Error> + Send + 'static) {
    let e = error_of(name, f).to_string();
    assert!(e.contains(message), "{name}: error {e:?} lacks {message:?}");
}

fn edge(u: usize, v: usize, w: f64, p: Option<f64>) -> Result<(), Error> {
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
    expect(
        "parallel boundary edge",
        "Edge (3, boundary) already exists",
        || {
            let mut m = Matching::new();
            m.add_boundary_edge(3, &[], 1.0, None, MergeStrategy::Disallow)?;
            m.add_boundary_edge(3, &[], 1.0, None, MergeStrategy::Disallow)
        },
    );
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
    // Past 64 observables only decode_to_observables can give the prediction.
    for k in [64, usize::MAX] {
        expect(
            &format!("observable {k}"),
            "do not fit in a 64-bit prediction",
            move || {
                let mut m = Matching::new();
                m.add_edge(0, 1, &[k], 1.0, None, MergeStrategy::Disallow)?;
                m.decode(&[0, 1]).map(|_| ())
            },
        );
        let got = error_of_or_value(move || {
            let mut m = Matching::new();
            m.add_edge(0, 1, &[k], 1.0, None, MergeStrategy::Disallow)?;
            m.decode_to_observables(&[0, 1])
        });
        assert_eq!(got, [k], "observable {k}");
    }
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
    // Found by cargo-fuzz: subnormal weights overflowed the scaling to integers.
    for w in [3.36e-322, -1e-305, f64::from_bits(1)] {
        expect(&format!("weight {w:e} alone"), "too small", move || {
            let mut m = Matching::new();
            m.add_boundary_edge(0, &[], w, None, MergeStrategy::Disallow)?;
            m.decode(&[0]).map(|_| ())
        });
    }
    expect("correlated decoding of a plain DEM", "", || {
        let dem: Dem = "error(0.1) D0 D1".parse()?;
        Matching::from_dem(&dem)?
            .decode_correlated(&[0, 1])
            .map(|_| ())
    });
}

#[test]
fn tiny_weights_next_to_normal_ones_are_fine() {
    let mut m = Matching::new();
    m.add_edge(0, 1, &[0], 1e-310, None, MergeStrategy::Disallow)
        .unwrap();
    m.add_boundary_edge(1, &[1], 2.5, None, MergeStrategy::Disallow)
        .unwrap();
    // Weights are scaled to integers, as in PyMatching: 1e-310 rounds to 0.
    assert_eq!(m.decode_with_weight(&[0, 1]).unwrap(), (1, 0.0));
    assert_eq!(m.decode(&[0]).unwrap(), 0b11);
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
        move || -> Result<(), Error> {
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
        // L(2^63 - 1) would encode as the separator: D0 ^, silently losing the observable.
        ("error(0.1) D0 L9223372036854775807", "bad number"),
        ("error(0.1) D0 L9223372036854775808", "bad number"),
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
            "largest supported index",
        ),
        (
            "shift_detectors 9223372036854775807\nshift_detectors 9223372036854775807\n\
             shift_detectors 9",
            "overflows",
        ),
        ("repeat 1000000000000 {\nerror(0.1) D0\n}", "steps to load"),
        (
            "repeat 100000 {\nrepeat 100000 {\nerror(0.1) D0\n}\n}",
            "steps to load",
        ),
        // Found by cargo-fuzz: empty blocks still cost their iterations.
        (
            "repeat 255 {\nrepeat 255 {\nrepeat 255 {\nrepeat 255 {\nrepeat 0 {\n}\n}\n}\n}\n}",
            "steps to load",
        ),
        ("repeat 100000 {\nrepeat 100000 {\n}\n}", "steps to load"),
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

/// A path of `n` edges of weight `w`, nodes 0..=n.
fn path(n: usize, w: f64) -> Matching {
    let mut m = Matching::new();
    for i in 0..n {
        m.add_edge(i, i + 1, &[0], w, None, MergeStrategy::Disallow)
            .unwrap();
    }
    m
}

/// Found by cargo-fuzz: a region growing past 2^31 (about 64 edges at the largest weight)
/// overflowed the node's cached radius (an `int32_t` in PyMatching too), and decoding never
/// ended. Now long paths at the largest weight decode, or fail, as short ones do.
#[test]
fn regions_grow_past_two_to_the_31() {
    for n in [64, 65, 66, 67, 200, 1000] {
        for w in [MAX_EDGE_WEIGHT, 1.05] {
            // An odd syndrome on a path without a boundary has no matching.
            expect(
                &format!("one event, {n} edges"),
                "No perfect matching",
                move || path(n, w).decode(&[n]).map(|_| ()),
            );
            // Both ends: matched along the whole path.
            let r = error_of_or_value(move || path(n, w).decode_to_edges(&[0, n]));
            assert_eq!(r.len(), n, "{n} edges of weight {w}");
            let mut m = path(n, MAX_EDGE_WEIGHT);
            assert_eq!(
                m.decode_with_weight(&[0, n]).unwrap(),
                (n as u64 % 2, n as f64 * MAX_EDGE_WEIGHT)
            );
        }
    }
}

/// The same bug in a realistic shape: one event in the middle of a long line with a
/// boundary at each end and uniform non-integer weights (a repetition code of distance
/// 140 from a detector error model). PyMatching 2.4 hangs here.
#[test]
fn an_event_far_from_the_boundary_decodes() {
    // (nodes, weight, event): the event is k + 1 edges from the left boundary (observable
    // 0) and n - k from the right.
    for (n, w, k) in [
        (140, 2.3, 70),
        (300, 6.9, 149),
        (2000, 0.5, 1000),
        (2000, 0.5, 998),
    ] {
        let toward_left = k + 1 < n - k;
        let r = error_of_or_value(move || {
            let mut m = Matching::new();
            m.add_boundary_edge(0, &[0], w, None, MergeStrategy::Disallow)?;
            for i in 0..n - 1 {
                m.add_edge(i, i + 1, &[], w, None, MergeStrategy::Disallow)?;
            }
            m.add_boundary_edge(n - 1, &[], w, None, MergeStrategy::Disallow)?;
            Ok((m.decode(&[k])?, toward_left))
        });
        assert_eq!(r.0, r.1 as u64, "line of {n}");
    }
}

/// Runs `f` with a time limit, panics caught; its value.
fn error_of_or_value<T: Send + 'static>(
    f: impl FnOnce() -> Result<T, Error> + Send + 'static,
) -> T {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(catch_unwind(AssertUnwindSafe(f)));
    });
    match rx.recv_timeout(Duration::from_secs(10)) {
        Err(_) => panic!("no answer within 10 s"),
        Ok(Err(_)) => panic!("panicked"),
        Ok(Ok(r)) => r.unwrap(),
    }
}

#[test]
fn errors_say_what_kind_they_are() {
    use Error::*;
    let kind = |e: Error| match e {
        Parse { .. } => "parse",
        InvalidModel(_) => "model",
        InvalidSyndrome(_) => "syndrome",
        NoPerfectMatching => "no matching",
        Unsupported(_) => "unsupported",
        _ => "other",
    };
    let parse = |t: &str| t.parse::<Dem>().map(|_| ());
    assert_eq!(
        parse("error(0.1) D0\nbogus D1"),
        Err(Parse {
            line: 2,
            message: "unknown instruction 'bogus'".into()
        })
    );
    let unclosed = parse("error(0.1) D0\nrepeat 3 {\n  error(0.1) D0\n");
    assert!(
        matches!(unclosed, Err(Parse { line: 2, .. })),
        "{unclosed:?}"
    );
    assert_eq!(
        parse("repeat 2 {\n}\n}").unwrap_err().to_string(),
        "line 3: '}' without an open repeat block"
    );
    type Case = Box<dyn Fn() -> Result<(), Error>>;
    let cases: Vec<(&str, Case)> = vec![
        ("model", Box::new(|| edge(0, 1, f64::NAN, None))),
        ("model", Box::new(|| edge(0, 1, 1.0, Some(2.0)))),
        (
            "model",
            Box::new(|| {
                Matching::from_dem(&"error(0.1) D0\nshift_detectors 9223372036854775807\nshift_detectors 9223372036854775807\nshift_detectors 9\nerror(0.1) D0".parse()?).map(|_| ())
            }),
        ),
        (
            "syndrome",
            Box::new(|| path(3, 1.0).decode(&[7]).map(|_| ())),
        ),
        (
            "syndrome",
            Box::new(|| path(3, 1.0).decode(&[1, 1]).map(|_| ())),
        ),
        (
            "no matching",
            Box::new(|| {
                let mut m = Matching::new();
                m.add_edge(0, 1, &[], 1.0, None, MergeStrategy::Disallow)?;
                m.decode(&[0]).map(|_| ())
            }),
        ),
        (
            "unsupported",
            Box::new(|| {
                Matching::from_dem(&"error(0.1) D0 D1".parse()?)?
                    .decode_correlated(&[0, 1])
                    .map(|_| ())
            }),
        ),
        (
            "unsupported",
            Box::new(|| {
                Matching::from_dem_with_correlations(&"error(0.6) D0 D1".parse()?).map(|_| ())
            }),
        ),
    ];
    for (k, (want, f)) in cases.into_iter().enumerate() {
        let e = f().expect_err(&format!("case {k}"));
        assert_eq!(kind(e.clone()), want, "case {k}: {e}");
    }
    // The error type works with `?` in functions returning `Box<dyn Error>`.
    fn boxed() -> Result<(), Box<dyn std::error::Error + Send + Sync>> {
        Err(Error::NoPerfectMatching)?
    }
    assert!(
        boxed()
            .unwrap_err()
            .to_string()
            .starts_with("No perfect matching")
    );
}
