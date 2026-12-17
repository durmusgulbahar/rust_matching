//! Models built in code, with any targets and probabilities (the parser never makes
//! some of these): loading must refuse or accept, never crash.
#![no_main]
use libfuzzer_sys::arbitrary::{self, Arbitrary};
use libfuzzer_sys::fuzz_target;
use rust_matching::{Dem, DemInstruction};

mod common;

#[derive(Arbitrary, Debug)]
enum Inst {
    Error(f64, Vec<u64>),
    SmallError(u8, Vec<u8>),
    Detector(u64),
    Observable(u64),
    Shift(u64),
    Repeat(u8, Vec<Inst>),
}

fn convert(insts: &[Inst], depth: usize) -> Dem {
    let tag = String::new;
    let instructions = insts
        .iter()
        .filter_map(|i| {
            Some(match i {
                Inst::Error(p, t) => DemInstruction::Error {
                    probability: *p,
                    targets: t.clone(),
                    tag: tag(),
                },
                // Common shapes: small detectors, a few observables, separators.
                Inst::SmallError(p, t) => DemInstruction::Error {
                    probability: *p as f64 / 255.0,
                    targets: t
                        .iter()
                        .map(|&x| match x {
                            250..=255 => u64::MAX,
                            200..=249 => (1 << 63) | (x as u64 - 200),
                            _ => x as u64 % 40,
                        })
                        .collect(),
                    tag: tag(),
                },
                Inst::Detector(t) => DemInstruction::Detector {
                    coords: vec![],
                    target: *t,
                    tag: tag(),
                },
                Inst::Observable(t) => DemInstruction::LogicalObservable {
                    target: *t | (1 << 63),
                    tag: tag(),
                },
                Inst::Shift(s) => DemInstruction::ShiftDetectors {
                    coords: vec![],
                    shift: *s,
                    tag: tag(),
                },
                Inst::Repeat(count, body) if depth < 4 => DemInstruction::Repeat {
                    count: *count as u64,
                    body: convert(body, depth + 1),
                    tag: tag(),
                },
                Inst::Repeat(..) => return None,
            })
        })
        .collect();
    Dem { instructions }
}

fuzz_target!(|input: (Vec<Inst>, Vec<u8>)| {
    let (insts, events) = input;
    common::load_and_decode(&convert(&insts, 0), &events);
});
