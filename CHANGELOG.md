# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the
crate follows [semantic versioning](https://semver.org/).

## [0.1.1] - 2026-12-29

### Fixed
- Python: `decode_batch(..., bit_packed_shots=True)` gave wrong predictions, without an
  error, for packed shots that were not a `uint8` array (a list, or `int64`): each byte
  counted as one detection event. Bytes in any type are now read as such, and numbers other
  than 0 to 255 are an error.
- Python: threads can share a `Matching`. A call during another thread's decoding failed
  with "Already borrowed"; now it waits, as in PyMatching.
- Loading a model counts the targets of its errors in `MAX_LOAD_STEPS`, and
  `from_check_matrix` the observables of its columns. A few KB with a long error in a large
  `repeat` block could take hours or exhaust the memory.
- Python: `set_boundary_nodes` refuses an index past the limit at once, not at the next
  decode.
- The error for a parallel boundary edge says `(3, boundary)`, not
  `(3, 18446744073709551615)`.

## [0.1.0] - 2026-12-29

First release: a Rust port of PyMatching 2.4's sparse blossom decoder.

### Added
- `Matching`: graphs built edge by edge (`add_edge`, `add_boundary_edge`, merge
  strategies, boundary nodes) or from a detector error model (`from_dem`,
  `from_dem_with_correlations`).
- Decoding to observables, with the solution weight, and to edges. Correlated
  (two-pass) matching.
- `set_reweighting_strength` (Python: `reweighting_strength`): weaker discounts in
  correlated matching, for low error rates, where the standard rule loses the code's
  distance (arXiv:2610.26785, PyMatching issue 193). The same definition as PyMatching's
  open pull request 188. The default, 1, keeps PyMatching 2.4's results.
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
- `decode_to_matched_pairs`: which detection events are matched to each other or to the
  boundary (PyMatching's `decode_to_matched_dets_array`); and
  `decode_to_matched_pairs_correlated`, which PyMatching 2.4 doesn't have.
- `to_bytes` and `from_bytes`: a graph as bytes, to save it or send it to another process.
- `ensure_num_nodes` and `ensure_num_observables`, for nodes and observables on no edge.
- Any number of observables: `decode_to_observables` (and its correlated form) gives
  the flipped observables as a list, `decode_to_observables_with_weight` the solution's
  weight too. Past 64 the prediction is read off the solution's
  edges, as PyMatching does; `decode` and the other `u64` forms refuse such graphs.

### Python (`pip install rust-matching`, Python 3.10 or later)
- `python/`: a PyMatching-compatible `Matching` (`from_detector_error_model`,
  `from_check_matrix` with repetitions and a faults matrix, both also through `Matching(...)`,
  `add_edge`, `decode`, `decode_batch` with bit-packed shots and predictions,
  `decode_to_edges_array`, `decode_to_matched_dets_array`, `decode_to_matched_dets_dict`,
  `from_stim_circuit`, `from_stim_circuit_file`, correlations) and sinter decoders
  (`rust_matching.sinter_decoders()`).
- Beyond PyMatching 2.4: `Matching` objects can be pickled and copied, and
  `decode_to_matched_dets_array` and `decode_to_matched_dets_dict` take
  `enable_correlations`.

### Fixed, compared with PyMatching 2.4
- Decoding no longer hangs once a region grows past 2^31. That is about 64 edges at the
  largest weight; for example, one event 70 edges from the boundary of a distance-140
  repetition code with non-integer weights. PyMatching keeps the cached radius in an
  `int32_t`.
- Correlated models with parallel errors just below probability 0.5 load. Merging them can
  round their weight to a tiny negative number, and PyMatching then refuses the model
  (its issue 196), depending on the order of the errors.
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
From PyMatching's Python class:
- `add_noise`.
- NetworkX and rustworkx: loading, `to_networkx`, `to_rustworkx`; `draw`.
- `load_from_check_matrix`: use `from_check_matrix`.
- Queries: `has_edge`, `get_edge_data`, `has_boundary_edge`, `get_boundary_edge_data`
  (see `edges()`), the `boundary` property, `ensure_num_fault_ids`.
