//! The `.dem` parser and loading of `repeat` blocks. The parser is checked against Stim's
//! output in the Rusq repository (982 folded models); here: syntax, errors and a model
//! written out by hand.

use rust_matching::dem::{OBSERVABLE_BIT, SEPARATOR};
use rust_matching::{Dem, DemInstruction, Matching};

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
fn repeats_and_shifts_load_as_written_out() {
    let folded: Dem = "error(0.1) D0\nrepeat 3 {\n error(0.2) D0 D1 L0\n detector(1, 2) D1\n \
                       shift_detectors(0, 1) 1\n}\nerror(0.3) D0"
        .parse()
        .unwrap();
    // The same model by hand, shifts applied: the third block ends at shift 3.
    let flat: Dem = "error(0.1) D0\nerror(0.2) D0 D1 L0\nerror(0.2) D1 D2 L0\n\
                     error(0.2) D2 D3 L0\nerror(0.3) D3\ndetector D3"
        .parse()
        .unwrap();
    for correlations in [false, true] {
        let load = |d: &Dem| {
            if correlations {
                Matching::from_dem_with_correlations(d).unwrap()
            } else {
                Matching::from_dem(d).unwrap()
            }
        };
        let (mut a, mut b) = (load(&folded), load(&flat));
        assert_eq!(
            (a.num_detectors(), a.num_edges(), a.num_observables()),
            (b.num_detectors(), b.num_edges(), b.num_observables())
        );
        assert_eq!(a.num_detectors(), 4);
        for events in [vec![0], vec![1, 3], vec![0, 1, 2, 3], vec![2], vec![3]] {
            assert_eq!(
                a.decode_to_edges(&events).unwrap(),
                b.decode_to_edges(&events).unwrap()
            );
            assert_eq!(
                a.decode_with_weight(&events).unwrap(),
                b.decode_with_weight(&events).unwrap()
            );
        }
    }
}
