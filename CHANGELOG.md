# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the
crate follows [semantic versioning](https://semver.org/).

## [Unreleased]

First release, 0.1.0: a Rust port of PyMatching 2.4's sparse blossom decoder.

### Added
- `Matching`: graphs built edge by edge (`add_edge`, `add_boundary_edge`, merge
  strategies, boundary nodes) or from a detector error model (`from_dem`,
  `from_dem_with_correlations`).
- Decoding to observables, with the solution weight, and to edges. Correlated
  (two-pass) matching.
- `Error`: what went wrong, by kind (`Parse` with the line, `InvalidModel`,
  `InvalidSyndrome`, `NoPerfectMatching`, `Unsupported`); messages worded as
  PyMatching's where it has the same error.
- `Matching::edge` and `Matching::edges` give an edge's weight, probability and
  observables as an `EdgeData`.
- `Dem`: Stim's `.dem` text, parsed. `repeat` blocks are walked, not expanded in memory.
- Predictions and weights identical to PyMatching 2.4 on every shot (Linux x86-64; see
  the README for platforms).
- `decode_batch` (and its correlated form): shots bit-packed as Stim writes them
  (`b8`), predictions bit-packed back, as PyMatching's `decode_batch` with
  `bit_packed_shots` and `bit_packed_predictions`.
- Any number of observables: `decode_to_observables` (and its correlated form) gives
  the flipped observables as a list. Past 64 the prediction is read off the solution's
  edges, as PyMatching does; `decode` and the other `u64` forms refuse such graphs.

### Python (not on PyPI yet)
- `python/`: a PyMatching-compatible `Matching` (`from_detector_error_model`,
  `add_edge`, `decode`, `decode_batch` with bit-packed shots and predictions,
  `decode_to_edges_array`, correlations) and sinter decoders
  (`rust_matching.sinter_decoders()`).

### Fixed, compared with PyMatching 2.4
- Decoding no longer hangs once a region grows past 2^31. That is about 64 edges at the
  largest weight; for example, one event 70 edges from the boundary of a distance-140
  repetition code with non-integer weights. PyMatching keeps the cached radius in an
  `int32_t`.
- Ties no longer depend on the order of the detection events: events are sorted first.
- Bad input returns an error where PyMatching accepts it silently or misbehaves:
  - NaN weights;
  - probabilities outside [0, 1];
  - node indices past `MAX_NODE_INDEX`;
  - weights too small to scale to integers;
  - models taking more than `MAX_LOAD_STEPS` steps to load;
  - graphs past `MAX_EDGES` edges or `MAX_CORRELATED_PAIRS` correlated pairs, `repeat`
    blocks nested past `MAX_BLOCK_DEPTH`, and batches whose predictions take more than
    `MAX_BATCH_OUTPUT` bytes: a few bytes of input could exhaust the memory or the stack;
  - `L9223372036854775807` (2^63 - 1), which encodes as the separator `^`.

### Not ported yet
- Decoding to matched pairs.
