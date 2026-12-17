//! The `.dem` parser and `flattened`. The parser is checked against Stim's output in the
//! Rusq repository (982 folded models); here: syntax, errors and flattening by hand.

use rust_matching::dem::{OBSERVABLE_BIT, SEPARATOR};
use rust_matching::{Dem, DemInstruction, Matching};

fn err(p: f64, targets: &[u64]) -> DemInstruction {
    DemInstruction::Error {
        probability: p,
        targets: targets.to_vec(),
        tag: String::new(),
    }
}

#[test]
fn parses_stim_syntax() {
    let text = "# comment\nERROR[a\\Cb](0.125) D0 ^ D1 L2 # trailing\n\nrepeat[r] 2 {\n    \
                detector(1.5, -2) D3\n    shift_detectors(0, 1) 4\n}\nlogical_observable L7\n";
    let dem: Dem = text.parse().unwrap();
    assert_eq!(dem.instructions.len(), 3);
    assert_eq!(
        dem.instructions[0],
        DemInstruction::Error {
            probability: 0.125,
            targets: vec![0, SEPARATOR, 1, 2 | OBSERVABLE_BIT],
            tag: "a]b".into(),
        }
    );
    let DemInstruction::Repeat { count, body, tag } = &dem.instructions[1] else {
        panic!("{:?}", dem.instructions[1]);
    };
    assert_eq!((*count, body.instructions.len(), tag.as_str()), (2, 2, "r"));
    assert_eq!(
        dem.instructions[2],
        DemInstruction::LogicalObservable {
            target: 7 | OBSERVABLE_BIT,
            tag: String::new()
        }
    );
}

#[test]
fn rejects_bad_input() {
    for bad in [
        "error(1.5) D0",
        "error D0",
        "error(0.1) X0",
        "detector L0",
        "logical_observable D0",
        "repeat 2 {\nerror(0.1) D0",
        "}",
        "shift_detectors D1",
        "frobnicate D0",
        "error[unclosed(0.1) D0",
        "repeat 2\nerror(0.1) D0",
    ] {
        assert!(Dem::from_dem_str(bad).is_err(), "{bad:?} parsed");
    }
}

#[test]
fn flattening_applies_shifts_and_repeats() {
    let dem: Dem = "error(0.1) D0\nrepeat 3 {\n error(0.2) D0 D1 L0\n detector(1, 2) D1\n \
                    shift_detectors(0, 1) 1\n}\nerror(0.3) D0"
        .parse()
        .unwrap();
    let flat = dem.flattened();
    let errors: Vec<&DemInstruction> = flat
        .instructions
        .iter()
        .filter(|i| matches!(i, DemInstruction::Error { .. }))
        .collect();
    assert_eq!(
        errors,
        vec![
            &err(0.1, &[0]),
            &err(0.2, &[0, 1, OBSERVABLE_BIT]),
            &err(0.2, &[1, 2, OBSERVABLE_BIT]),
            &err(0.2, &[2, 3, OBSERVABLE_BIT]),
            &err(0.3, &[3]),
        ]
    );
    assert!(flat.instructions.iter().any(|i| *i
        == DemInstruction::Detector {
            coords: vec![1.0, 4.0],
            target: 3,
            tag: String::new()
        }));
    // The folded and the flat model give the same decoder.
    let mut a = Matching::from_dem(&dem).unwrap();
    let mut b = Matching::from_dem(&flat).unwrap();
    assert_eq!(
        (a.num_detectors(), a.num_edges()),
        (b.num_detectors(), b.num_edges())
    );
    for events in [vec![0], vec![1, 3], vec![0, 1, 2, 3], vec![2]] {
        assert_eq!(
            a.decode_with_weight(&events).unwrap(),
            b.decode_with_weight(&events).unwrap()
        );
    }
}
