// Shared by the fuzz targets.
#![allow(dead_code)]
use rust_matching::{Dem, DemInstruction, Matching};

/// Nodes and instructions above these are valid but take memory or time by design: memory
/// grows with the largest node index, and sparse blossom is slow on adversarial graphs (a
/// model of 13,372 nodes found by the fuzzer takes 32 s per decode here, 40 s in
/// PyMatching; one of 1,035 nodes takes about a second under the sanitizer). Skipped, so the
/// fuzzer looks for crashes and hangs only.
pub const MAX_NODES: usize = 500;
pub const MAX_EXPANDED: u128 = 1_000_000;

/// As rust_matching counts it.
pub fn expanded_len(dem: &Dem) -> u128 {
    dem.instructions
        .iter()
        .map(|i| match i {
            DemInstruction::Repeat { count, body, .. } => (*count as u128)
                .saturating_mul(expanded_len(body).saturating_add(1))
                .saturating_add(1),
            DemInstruction::Error { targets, .. } => 1 + targets.len() as u128,
            _ => 1,
        })
        .fold(0, u128::saturating_add)
}

/// An upper bound on the largest detector id after shifts (saturating).
pub fn detector_bound(dem: &Dem) -> u128 {
    fn walk(dem: &Dem) -> (u128, u128) {
        // (largest target before the block's own shifts, total shift of the block)
        let (mut top, mut shift) = (0u128, 0u128);
        for i in &dem.instructions {
            match i {
                DemInstruction::Error { targets, .. } => {
                    for &t in targets {
                        if t >> 63 == 0 {
                            top = top.max(shift.saturating_add(t as u128));
                        }
                    }
                }
                DemInstruction::Detector { target, .. } => {
                    top = top.max(shift.saturating_add(*target as u128));
                }
                DemInstruction::ShiftDetectors { shift: s, .. } => {
                    shift = shift.saturating_add(*s as u128);
                }
                DemInstruction::Repeat { count, body, .. } => {
                    let (t, s) = walk(body);
                    let all = (*count as u128).saturating_mul(s);
                    if *count > 0 {
                        top = top.max(
                            shift
                                .saturating_add(all.saturating_sub(s))
                                .saturating_add(t),
                        );
                    }
                    shift = shift.saturating_add(all);
                }
                DemInstruction::LogicalObservable { .. } => {}
            }
        }
        (top, shift)
    }
    walk(dem).0
}

/// Decodes a few syndromes made from `bytes` with every decoding function. Errors are
/// fine; panics are what the fuzzer finds.
pub fn decode_all(m: &mut Matching, bytes: &[u8]) {
    let n = m.num_nodes();
    if n > MAX_NODES {
        return;
    }
    let mut events: Vec<usize> = bytes.iter().map(|&b| b as usize % (n + 2)).collect();
    for round in 0..3 {
        match round {
            1 => {
                events.sort();
                events.dedup();
            }
            2 => events.retain(|&e| e % 2 == 0),
            _ => {}
        }
        let plain = m.decode_with_weight(&events);
        let _ = m.decode_to_edges(&events);
        let _ = m.decode_to_matched_pairs(&events);
        let _ = m.decode_correlated_with_weight(&events);
        let _ = m.decode_to_edges_correlated(&events);
        let list = m.decode_to_observables(&events);
        let _ = m.decode_to_observables_correlated(&events);
        // At most 64 observables, the list is the mask's.
        if let (Ok((mask, _)), Ok(list)) = (&plain, &list) {
            let bits: Vec<usize> = (0..64).filter(|k| mask >> k & 1 == 1).collect();
            assert_eq!(list, &bits);
        }
        assert_eq!(plain.is_ok(), list.is_ok() && m.num_observables() <= 64);
        // The same shot bit-packed.
        let width = events.iter().max().map_or(1, |&e| e + 1);
        let mut packed = vec![0u8; width.div_ceil(8)];
        events.iter().for_each(|&e| packed[e / 8] ^= 1 << (e % 8));
        let batch = m.decode_batch(&packed, width);
        if let (Ok(list), Ok(batch)) = (&list, &batch) {
            let unpacked: Vec<usize> = (0..batch.len() * 8)
                .filter(|&k| batch[k / 8] >> (k % 8) & 1 == 1)
                .collect();
            if round > 0 {
                assert_eq!(list, &unpacked); // distinct events only
            }
        }
    }
}

/// The DEM's helpers and both loaders, then decoding.
pub fn load_and_decode(dem: &Dem, bytes: &[u8]) {
    let size = expanded_len(dem);
    if size > MAX_EXPANDED {
        // Past the crate's limit the model must be refused, at once. Below it a large
        // model is walked, which takes time by design: skipped.
        if size > rust_matching::MAX_LOAD_STEPS as u128 {
            assert!(Matching::from_dem(dem).is_err());
            assert!(Matching::from_dem_with_correlations(dem).is_err());
        }
        return;
    }
    if detector_bound(dem) > MAX_NODES as u128 {
        // Valid models may have huge detector ids; memory grows with them by design. Load
        // small ones only (the limits and overflow checks), and decode nothing.
        if size <= 10_000 {
            let _ = Matching::from_dem(dem);
            let _ = Matching::from_dem_with_correlations(dem);
        }
        return;
    }
    for correlations in [false, true] {
        let built = if correlations {
            Matching::from_dem_with_correlations(dem)
        } else {
            Matching::from_dem(dem)
        };
        if let Ok(mut m) = built {
            decode_all(&mut m, bytes);
        }
    }
}
