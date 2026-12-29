//! Small inputs that ask for huge memory, time or stack get an error, quickly: the inputs
//! of the 2026-12-22 security review and their neighbors. Before the limits most of these
//! aborted the process.

use rust_matching::{
    Dem, DemInstruction, Error, MAX_BLOCK_DEPTH, MAX_NODE_INDEX, Matching, MergeStrategy,
};
use std::time::Instant;

fn dem(text: &str) -> Dem {
    text.parse().unwrap()
}

/// Runs `f`, which must fail with an error mentioning `part`, within `seconds`.
fn refused<T>(what: &str, part: &str, seconds: f64, f: impl FnOnce() -> Result<T, Error>) {
    let start = Instant::now();
    match f() {
        Ok(_) => panic!("{what}: accepted"),
        Err(e) => assert!(e.to_string().contains(part), "{what}: {e}"),
    }
    let t = start.elapsed().as_secs_f64();
    assert!(t < seconds, "{what}: took {t} s");
}

#[test]
fn large_node_indices_are_refused() {
    for text in [
        "error(0.1) D4000000000",
        "error(0.1) D0 D16777216",
        "detector D16777216",
        "shift_detectors 16777216\nerror(0.1) D0",
    ] {
        let d = dem(text);
        refused(text, "largest supported index", 1.0, || {
            Matching::from_dem(&d)
        });
        refused(text, "largest supported index", 1.0, || {
            Matching::from_dem_with_correlations(&d)
        });
    }
    let mut m = Matching::new();
    m.set_boundary_nodes(&[MAX_NODE_INDEX + 1]);
    refused("boundary", "largest supported index", 1.0, || m.prepare());
    m.set_boundary_nodes(&[usize::MAX]);
    refused("boundary", "largest supported index", 1.0, || m.prepare());
    // A large index within the limit decodes.
    let mut m = Matching::from_dem(&dem("error(0.1) D1000000 L0")).unwrap();
    assert_eq!(m.decode(&[1_000_000]).unwrap(), 1);
}

/// The targets of an error cost time and memory too: a few KB of text could ask for hours
/// (repeated targets) or 270 GB (2,000 observables on each of 2^24 edges).
#[test]
fn long_errors_are_counted_by_their_targets() {
    let observables: Vec<String> = (0..2000).map(|k| format!("L{k}")).collect();
    let texts = [
        format!(
            "repeat 500000000 {{\nerror(0.1) D0{}\n}}",
            " L0".repeat(10_000)
        ),
        format!(
            "repeat 16000000 {{\nerror(0.1) D0 {}\nshift_detectors 1\n}}",
            observables.join(" ")
        ),
    ];
    for text in &texts {
        let d = dem(text);
        refused("long errors", "steps to load", 1.0, || {
            Matching::from_dem(&d)
        });
        refused("long errors", "steps to load", 1.0, || {
            Matching::from_dem_with_correlations(&d)
        });
    }
    // The same errors a few times are fine.
    let d = dem(&texts[1].replace("16000000", "10"));
    let mut m = Matching::from_dem(&d).unwrap();
    assert_eq!(m.decode_to_observables(&[9]).unwrap().len(), 2000);
}

/// What the message counts: an instruction, each of its targets, an iteration.
#[test]
fn the_steps_of_a_model() {
    let n = 1u64 << 30;
    let d = dem(&format!(
        "error(0.1) D0 D1 ^ D2 L0\nrepeat {n} {{\nerror(0.1) D0 L0\ndetector D1\n}}"
    ));
    let steps = (1 + 5) + 1 + n * (1 + (1 + 2) + 1);
    refused("steps", &format!("takes {steps} steps"), 1.0, || {
        Matching::from_dem(&d)
    });
}

/// The review's model of 357,913,941 edges, and the longest such chain (5 steps an edge)
/// within the steps: refused without expanding them.
#[test]
fn a_chain_of_edges_is_refused_at_once() {
    for (n, part) in [
        (357_913_941, "steps to load"),
        ((1 << 30) / 5, "largest supported index"),
    ] {
        let d = dem(&format!(
            "repeat {n} {{\nshift_detectors 1\nerror(0.1) D0 D1\n}}"
        ));
        refused("chain", part, 1.0, || Matching::from_dem(&d));
    }
}

#[test]
fn nesting_is_bounded() {
    let text = |n: usize| "repeat 1 {\n".repeat(n) + "error(0.1) D0 L0\n" + &"}\n".repeat(n);
    let mut m = Matching::from_dem(&dem(&text(MAX_BLOCK_DEPTH))).unwrap();
    assert_eq!(m.decode(&[0]).unwrap(), 1);
    for n in [MAX_BLOCK_DEPTH + 1, 200_000] {
        match text(n).parse::<Dem>() {
            Err(Error::Parse { line, message }) => {
                assert_eq!(line, MAX_BLOCK_DEPTH + 1);
                assert!(message.contains("nested"), "{message}");
            }
            other => panic!("{n}: {other:?}"),
        }
    }
    // Built in code, past the parser.
    let mut d = dem("error(0.1) D0");
    for _ in 0..=MAX_BLOCK_DEPTH {
        d = Dem {
            instructions: vec![DemInstruction::Repeat {
                count: 1,
                body: d,
                tag: String::new(),
            }],
        };
    }
    refused("built", "nested", 1.0, || Matching::from_dem(&d));
}

#[test]
fn correlated_pairs_are_bounded() {
    let parts = |n: usize| -> String {
        let parts: Vec<String> = (0..n).map(|k| format!("D{}", k)).collect();
        format!("error(0.1) {}", parts.join(" ^ "))
    };
    // More than 2^30 pairs, counted before loading.
    for n in [40_000, 100_000] {
        let d = dem(&parts(n));
        refused("parts", "correlated edges", 1.0, || {
            Matching::from_dem_with_correlations(&d)
        });
        Matching::from_dem(&d).unwrap(); // no pairs without correlations
    }
    // The same pairs again and again take no memory, but time.
    let d = dem(&format!("repeat 1000000 {{\n{}\n}}", parts(300)));
    refused("repeated", "correlated edges", 1.0, || {
        Matching::from_dem_with_correlations(&d)
    });
    // The review's 20,000 parts: 4 * 10^8 pairs, refused when the table fills up. Slow
    // (it holds 2^26 pairs by then), so in the ignored test below.
    // Some hundreds of parts are fine.
    let mut m = Matching::from_dem_with_correlations(&dem(&parts(500))).unwrap();
    m.decode_correlated(&[0, 499]).unwrap();
}

/// `cargo test --release -- --ignored`: takes some 3 GB and 10 s.
#[test]
#[ignore]
fn the_table_of_pairs_stops_growing() {
    let parts: Vec<String> = (0..20_000).map(|k| format!("D{k}")).collect();
    let d = dem(&format!("error(0.1) {}", parts.join(" ^ ")));
    refused("parts", "correlated edges", 120.0, || {
        Matching::from_dem_with_correlations(&d)
    });
}

/// Where the largest detector of nested, shifted blocks lies, against the graph built.
#[test]
fn the_node_limit_counts_shifts_as_loading_does() {
    let limit = MAX_NODE_INDEX as u64;
    let text = |t: u64| {
        format!(
            "shift_detectors 5\nrepeat 3 {{\nshift_detectors 7\nrepeat 4 {{\nerror(0.1) D{t}\n\
             shift_detectors 2\n}}\n}}\nrepeat 0 {{\nerror(0.1) D99999999999\n}}"
        )
    };
    // 5 + two outer iterations of 7 + 4 * 2, then 7 + 3 * 2.
    let shift = 5 + 2 * 15 + 7 + 6;
    let nodes = |t| Matching::from_dem(&dem(&text(t))).map(|m| m.num_nodes() as u64);
    assert_eq!(nodes(10).unwrap(), 10 + shift + 1);
    assert_eq!(nodes(limit - shift).unwrap(), limit + 1);
    assert!(nodes(limit - shift + 1).is_err());
}

#[test]
fn batch_output_is_bounded() {
    let mut m = Matching::from_dem(&dem("error(0.1) D0 L1048575")).unwrap();
    let shots = vec![0u8; 16 * 1024]; // 16 KB in, 2 GB out
    refused("batch", "smaller batches", 1.0, || {
        m.decode_batch(&shots, 1)
    });
    // Smaller batches of the same graph work, and a bad shot is still reported.
    let out = m.decode_batch(&[1, 0, 1], 1).unwrap();
    assert_eq!(out.len(), 3 << 17);
    let last = (1 << 17) - 1;
    assert_eq!(
        [out[last], out[last + (1 << 17)], out[last + (2 << 17)]],
        [128, 0, 128]
    );
    assert!(m.decode_batch(&[0, 2], 8).is_err());
    // More output than the limit is fine if the input is as large: a byte per shot here.
    let mut m = Matching::new();
    m.add_boundary_edge(0, &[0], 1.0, None, MergeStrategy::Disallow)
        .unwrap();
    assert_eq!(m.decode_batch(&[1, 0], 1).unwrap(), [1, 0]);
}
