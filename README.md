# rust_matching

A fast minimum-weight perfect matching (MWPM) decoder for quantum error correction, for
Python and Rust. It is written in pure Rust: a port of
[PyMatching](https://github.com/oscarhiggott/PyMatching) 2's sparse blossom algorithm.

## Performance

**The same predictions as PyMatching 2.4, in 24% less time on average, up to 2.5× faster, with
about half the memory.**

| Compared with PyMatching 2.4 | Speed, average | Speed, best | Loading a model | Memory |
|---|---|---|---|---|
| Apple M3 | **1.27×** | 1.98× | 2.1× faster | 0.48× |
| AMD Ryzen 5 7500F (Linux) | **1.27×** | 2.47× | 2.2× faster | 0.51× |
| AMD EPYC 7763 (Linux) | **1.25×** | 1.91× | 2.2× faster | 0.51× |
| ARM Neoverse-V3 (Linux) | **1.46×** | 2.48× | 2.7× faster | 0.54× |

336 measurements on surface and repetition codes, plain and correlated, one thread, the same
Stim shots for both. rust_matching was slower in 2 of them, by at most 3%. The gain is largest
for large codes; memory is for models above 5 MB. [All measurements](#benchmarks).

## Install

### Python

```bash
pip install rust-matching
```

Code written for PyMatching ports by changing the import:

```python
from rust_matching import Matching  # was: from pymatching import Matching

m = Matching.from_detector_error_model(dem)  # a stim.DetectorErrorModel
predictions = m.decode_batch(shots)
```

It has a decoder for sinter too: see the [Python README](python/README.md).

### Rust

```bash
cargo add rust_matching
```

```rust
use rust_matching::{Dem, Matching};

let dem: Dem = std::fs::read_to_string("circuit.dem")?.parse()?;
let mut m = Matching::from_dem(&dem)?;
let observables = m.decode(&[3, 17, 18])?; // fired detectors -> predicted flips (bit k = L k)
```

## Features

- **Bit-identical to PyMatching 2.4:** same predictions and weights on every shot.
  Weights are discretized as PyMatching does, so ties break the same way.
- **Correlated matching** (PyMatching's `enable_correlations`), decoding to edges and to
  matched pairs of detection events. A
  [reweighting strength](#correlated-matching-at-low-error-rates) keeps it better than
  plain matching at low error rates.
- **Stim's detector error models** (`.dem` text) are read directly.
- **Saved graphs:** `to_bytes` and `from_bytes`; in Python, pickle.
- **No dependencies.** A decoder clones cheaply: the graph is shared, so one clone per
  thread scales across cores.

Changes are in the [CHANGELOG](CHANGELOG.md).

## How it is tested
- **Against PyMatching 2.4, exact** (`tests/matching.rs`, `tests/correlated.rs`): QEC
  circuits sampled with Stim, hand-written and random detector error models, and random
  graphs built edge by edge with every merge strategy. Predictions and weights are
  compared as exact doubles. Correlated matching is compared too: predictions, weights,
  solution edges in PyMatching's order, and refusals.
- **Against exact oracles, independent of PyMatching:**
  - Small random graphs: every edge subset is enumerated, for every syndrome.
  - Larger graphs (`tests/oracle.rs`): shortest paths for every pair of nodes, and dynamic
    programming over subsets of the detection events. This reaches non-planar graphs of
    up to 60 nodes and syndromes of up to 18 events, with boundary edges, boundary nodes
    and negative weights.
  - Checked: the exact weight, the observables among every optimal answer's, and a
    failure exactly when no correction exists.
  - The oracle itself is checked against the enumeration.
- **Properties** (`tests/properties.rs`), on random graphs:
  - the solution's edges flip exactly the detection events and add up to the reported
    weight;
  - no correction weighs less;
  - relabelling nodes and scaling weights keep the answer;
  - decoding is deterministic (again, on clones, across threads, in any event order) and
    ignores events on boundary nodes;
  - past 64 observables, the prediction is the XOR of the solution edges' observables
    (indices up to 2^40 here), and the masks' prediction when there are no ties.
- **Bad input** (`tests/bad_input.rs`): every case must return an error that says what
  is wrong, within a time limit, with no panic. Cases: NaN or out-of-range weights and
  probabilities, node and detector indices past the limit, a 64-bit prediction asked
  of more than 64 observables, bad syndromes, malformed `.dem` text, shift overflow, and `repeat` blocks too large
  to expand.
- **Differential fuzzing against PyMatching** (`fuzz/diff_pymatching.py`): random QEC
  circuits, detector error models (probabilities above 0.5, `repeat` blocks), graphs
  (weights at the 2^24 limit, every merge strategy), and models and graphs with 65 to
  300 observables. Every shot is compared for predictions, weights, solution edges and
  correlated results.
  CI runs 1500 new cases on every push to `main`.
  - 2026-12-17: 20,000 cases and 659,000 shots on Linux x86-64, with no difference.
  - 2026-12-22: 8,000 cases and 256,761 shots on another Linux x86-64 machine (Ryzen 5
    7500F, WSL2), with no difference.
  - A sabotage round (5 bugs planted in the decoder) was caught every time.
- **Crash fuzzing** (`fuzz/`, `cargo fuzz`, nightly Rust). Three targets:
  - `dem_text`: arbitrary `.dem` text;
  - `dem_struct`: models built in code, with any targets and probabilities;
  - `graph`: graphs built edge by edge, with any weights, probabilities, observables,
    merge strategies and boundary nodes.

  Whatever loads is decoded with every decoding function. Nothing may panic, overflow
  (overflow checks are on) or hang (30 s per input). Models above 500 nodes are loaded
  but not decoded, since sparse blossom is slow on adversarial graphs (see Limits). CI
  fuzzes each target for a minute from the saved corpus (`fuzz/corpus`). Inputs that
  once failed are kept as cases in `tests/bad_input.rs`. To run locally: `cd fuzz && cargo +nightly fuzz run -O -a
  dem_text`.
  - 2026-12-17: about 2 hours of CPU in five rounds, some 55 million runs. Found:
    - a hang inherited from PyMatching (below);
    - subnormal weights overflowing the scaling to integers;
    - `repeat` blocks whose cost was undercounted.
  - 2026-12-22: 5 minutes per target, 1.47 million runs: no failure.
- **Fixtures** are generated by `tests/data/gen_*_fixtures.py`, with `stim` and
  `pymatching` installed.

### Limits
- **Node indices** must be at most `MAX_NODE_INDEX` (2^24 − 1). Memory grows with the
  largest index used, to some 4 GB there.
- **Edges:** at most `MAX_EDGES` (2^25), and with correlations at most
  `MAX_CORRELATED_PAIRS` (2^26) pairs of correlated edges.
- **Nesting:** `repeat` blocks at most `MAX_BLOCK_DEPTH` (256) deep.
- **Batches:** `decode_batch` returns at most `MAX_BATCH_OUTPUT` (2^30) bytes, or as many
  as the shots take. Split larger batches.
- **Models** may take at most `MAX_LOAD_STEPS` (2^30) steps to load: one per instruction
  and one per target of an error, with `repeat` blocks expanded, plus one per iteration of
  each block. That is about 14 times a distance-25 memory experiment of 1000 rounds, which
  reaches the limit on edges before. `repeat` blocks are walked, not expanded in memory.
- **Time:** decoding is fast on QEC graphs, but sparse blossom can be slow on
  adversarial ones, in PyMatching too. Fuzzing found models whose errors have p > 0.5
  (so most edges are negative and flip the syndrome):
  - 50,000 nodes: 3.6 s per decode (PyMatching: 6.6 s), ×4 per doubling;
  - 13,372 nodes: 32 s (PyMatching: 40 s).
- **Probabilities** must be between 0 and 1. A NaN weight is refused. Where PyMatching
  accepts these silently, rust_matching returns an error.

### A hang fixed from PyMatching
PyMatching 2.4 keeps a node's cached radius in an `int32_t`, while regions grow in 64-bit
time. Weights are scaled so the largest is 2^24 − 1. Once a region grows past 2^31,
about 64 edges at the largest weight, the cached radius overflows and decoding never
ends. Example: one detection event 70 edges from the boundary, in a line of uniform
non-integer weights (a distance-140 repetition code). rust_matching keeps it in 64 bits.
Results below the threshold are unchanged, bit for bit.

### Correlated matching at low error rates
Standard correlated matching, PyMatching's rule and the default here, can do **worse than
plain matching** at low physical error rates. Under circuit-level noise it discounts
several edges for one first-pass edge, although that edge explains only one of them. The
second pass may then prefer a wrong correction made of discounted edges, and fail on
(d − 1)/2 faults, which a distance d code should correct. This is a known problem, not
found by us: it was reported in [arXiv:2610.26785](https://arxiv.org/abs/2610.26785)
(C. Hernando-Fuente et al., 2026) and in PyMatching's
[issue 193](https://github.com/oscarhiggott/PyMatching/issues/193).

The remedy is the paper's regularization, with the meaning it has in PyMatching's open
[pull request 188](https://github.com/oscarhiggott/PyMatching/pull/188):
`set_reweighting_strength(s)` in Rust, `reweighting_strength=s` in Python. An edge that
flips with probability q given the first pass is reweighted as if with min(s·q, 0.5). The
default, s = 1, keeps PyMatching 2.4's results bit for bit, **so the problem stays unless
you set it**.

Faults decoded wrongly (rotated surface code, memory Z, d rounds, p = 0.001; plain
matching: none):

| | s = 1 | 0.5 | 0.2 | 0.1 | 0.05 |
|---|---|---|---|---|---|
| d = 3, all 286 single faults | 6 | 2 | 0 | 0 | 0 |
| d = 5, all 1,906,128 pairs (two-qubit gate noise only) | 1173 | 633 | 167 | 28 | 4 |

Logical errors relative to plain matching (memory X, uniform circuit-level noise, the
same Stim shots in each row; below 1 is better than plain; the last column is the number
of plain matching's errors):

| d, p | s = 1 | 0.5 | 0.2 | 0.1 | 0.05 | plain errors |
|---|---|---|---|---|---|---|
| 3, 0.0001 | 3.84 | 0.86 | 0.84 | 0.83 | 0.84 | 540 |
| 3, 0.001 | 1.19 | 0.84 | 0.85 | 0.89 | 0.92 | 3517 |
| 5, 0.0005 | 1.00 | 0.75 | 0.57 | 0.58 | 0.65 | 526 |
| 5, 0.001 | 0.80 | 0.64 | 0.61 | 0.66 | 0.73 | 1175 |
| 5, 0.005 | 0.74 | 0.74 | 0.81 | 0.90 | 0.96 | 16011 |
| 7, 0.001 | 0.35 | 0.31 | 0.33 | 0.41 | 0.51 | 169 |
| 7, 0.005 | 0.56 | 0.57 | 0.68 | 0.81 | 0.91 | 12211 |

- **Choosing s:** the lower the error rate, the lower the best strength. In these rows 0.5
  is never much worse than 1, and 0.2 is better at p ≤ 0.0005. The paper fits a curve, and
  finds that too high is worse than too low. Sample your own circuit to calibrate.
- **It is not a complete fix at every strength:** at d = 5 some pairs still fail at 0.05.
- **The decomposition matters too** (issue 193): Stim's `decompose_errors` splits some
  errors into three parts, two of them of the same type. Splitting every error into one X
  and one Z part instead left no wrong single fault at d = 3 even at s = 1, and no wrong
  pair at d = 5 at s = 0.1 (189 at s = 1, memory Z). rust_matching uses the
  decomposition it is given.

### Ties
- **Event order:** detection events are decoded in ascending order, as PyMatching
  does, so the answer doesn't depend on the order they are given in. Ties between
  equally good matchings are broken by that order.
- **Edges vs prediction:** with integral weights, several shortest paths can tie. Then
  `decode_to_edges` may return a different optimal correction from the one whose
  observables `decode` reports: the prediction comes from the matching's regions, the
  edges from a separate shortest-path search. PyMatching does the same.

### Platforms
- rust_matching gives the same results on every platform: Rust never fuses
  multiply-adds.
- PyMatching's macOS arm64 wheel does fuse them. clang turns
  `p1 * (1 - p2) + p2 * (1 - p1)` into an FMA when parallel errors are merged, so on that
  platform a few solution weights differ from rust_matching in the last bits.
  Predictions and edges are still the same.
- PyMatching's Linux x86-64 wheel matches rust_matching bit for bit.

## Benchmarks
`benches/detailed.py` compares the two on the same Stim shots, one thread each:
- rotated surface code (d 5–25, p 0.0005–0.01), unrotated surface code, repetition code
  up to d = 401;
- plain and correlated decoding;
- load time, memory, latency and threads.

Full reports: [`benches/results`](benches/results), of `22d1699` on 2026-12-24 and 25.
Predictions were identical in all 336 measurements (84 per platform).
The two `linux-x86_64-wsl2-run*` reports there are older, from before the speed fix.

Ratio = rust_matching time / PyMatching time, geometric mean [range] (below 1:
rust_matching is faster). Memory is for models above 5 MB:

| platform | plain, p ≤ 0.002 | plain, p ≥ 0.005 | correlated, p ≤ 0.002 | correlated, p ≥ 0.005 | load time | memory |
|---|---|---|---|---|---|---|
| Apple M3 (macOS) | 0.75 [0.51–0.90] | 0.82 [0.52–0.86] | 0.79 [0.60–0.90] | 0.81 [0.51–0.94] | 0.47 | 0.48 |
| AMD Ryzen 5 7500F (Linux, WSL2) | 0.82 [0.47–0.99] | 0.81 [0.51–0.97] | 0.77 [0.47–1.03] | 0.75 [0.41–1.00] | 0.46 | 0.51 |
| AMD EPYC 7763 (Linux, GitHub runner) | 0.83 [0.74–0.97] | 0.83 [0.59–1.00] | 0.78 [0.61–0.98] | 0.77 [0.52–0.97] | 0.46 | 0.51 |
| Neoverse-V3 (Linux ARM64, GitHub runner) | 0.73 [0.54–0.92] | 0.77 [0.56–0.91] | 0.62 [0.40–0.94] | 0.64 [0.43–0.91] | 0.37 | 0.54 |

- **Slower than PyMatching in 2 of the 336 rows,** by 3% and by less than 1%: the
  repetition code at d = 25.
- **Faster where models are large:** large distances, correlated decoding and long
  repetition codes. Correlated d = 25 at p = 0.001 on the M3: 102 µs per shot against
  153 µs. The gain is smallest at d = 5, 1–10% in many rows.
- **About half the memory and under half the load time** for a decoder. For example, the
  rotated d = 25 correlated decoder: 129 MB against 295 MB, built in 196 ms against
  313 ms.
- **Latency on the M3, rotated d = 25, p = 0.001, plain:** 36 µs median, 49 µs at
  p99, 139 µs at worst.
- **Threads:** a decoder clone per thread scales with physical cores. Rotated d = 21,
  p = 0.001, plain: 2.0× at 2 threads; at 4 threads, 3.8× on the M3 and the Ryzen, and 3.9×
  on the 4-core ARM runner. PyMatching's `decode_batch` uses one thread.

GitHub runners are shared, so their times are a rough guide. The median spread of
repeats is 1–3%; between two runs on the Ryzen the times of one build differed by 1%
(median) and at most 19%.

To reproduce:
- `python benches/detailed.py`: the full report, on your machine (about 15 minutes;
  needs stim and pymatching). The "Benchmarks" workflow runs it on Linux.
- `python benches/compare_pymatching.py`: a quick table.
- `cargo bench`: Criterion benchmarks of decoding and loading.

## Examples
- `cargo run --release --example repetition_code`: a graph built edge by edge, sampled
  and decoded.
- `examples/decode_shots.rs`: decodes a file of Stim's bit-packed shots.

## References
- O. Higgott and C. Gidney, *Sparse Blossom: correcting a million errors per core
  second with minimum-weight matching*, Quantum 9, 1600 (2025), arXiv:2303.15933.
- PyMatching: <https://github.com/oscarhiggott/PyMatching>.
- C. Hernando-Fuente, J. Majaniemi, E. van Nieuwenburg and F. Frohnert, *Correlated
  decoding loses the surface code's effective distance below threshold*,
  arXiv:2610.26785 (2026): the reweighting strength.

## License
Apache-2.0. Derived from PyMatching (Apache-2.0); see [NOTICE](NOTICE).
Part of the [Rusq](https://github.com/durmusgulbahar/rusq) project, which uses it as its
matching decoder.
