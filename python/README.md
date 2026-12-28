# rust_matching for Python

Minimum-weight perfect matching (MWPM) decoder for quantum error correction: PyMatching 2's
sparse blossom in Rust ([rust_matching](https://github.com/durmusgulbahar/rust_matching)), with the
same predictions and a PyMatching-compatible `Matching` class.

```bash
pip install rust-matching
```

Wheels for Linux, macOS and Windows, Python 3.10 or later; no Rust needed. Code written for
PyMatching ports by changing the import:

```python
from rust_matching import Matching  # was: from pymatching import Matching
```

```python
import stim
import rust_matching

circuit = stim.Circuit.generated("surface_code:rotated_memory_x", distance=5, rounds=5,
                                 after_clifford_depolarization=0.001)
dem = circuit.detector_error_model(decompose_errors=True)
shots, observables = circuit.compile_detector_sampler().sample(10_000, separate_observables=True)

m = rust_matching.Matching.from_detector_error_model(dem)
predictions = m.decode_batch(shots)
print((predictions != observables).any(axis=1).mean())
```

Supported, as in PyMatching: `from_detector_error_model` (a `stim.DetectorErrorModel` or
its text), `from_detector_error_model_file`, `from_stim_circuit`, `from_stim_circuit_file`, `from_check_matrix` (`weights`,
`error_probabilities`, `repetitions`, `faults_matrix`, ...), `add_edge`, `add_boundary_edge`,
`set_boundary_nodes`, `decode`, `decode_batch` (`bit_packed_shots`,
`bit_packed_predictions`, `return_weights`), `decode_to_edges_array`,
`decode_to_matched_dets_array`, `decode_to_matched_dets_dict`, `edges`, and
`enable_correlations` for two-pass correlated matching. At low error rates pass
`reweighting_strength` below 1 with it (`decode`, `decode_batch`, `decode_to_edges_array`,
and `sinter_decoders(reweighting_strength=...)`): the default, 1, is PyMatching's rule,
which can do worse than plain matching there
([details](https://github.com/durmusgulbahar/rust_matching#correlated-matching-at-low-error-rates)). Any number of observables. Errors
raise `ValueError`.

From a check matrix (dense, or SciPy sparse), one edge per column:

```python
m = rust_matching.Matching([[1, 1, 0], [0, 1, 1]])
m.decode([1, 0])                          # array([1, 0, 0]): column 0 explains it
m.decode_to_matched_dets_array([1, 1])    # array([[0, 1]]): the two events are matched
```

Not in PyMatching 2.4: a `Matching` can be pickled (and copied with `copy.deepcopy`), so it
can be sent to other processes, and `decode_to_matched_dets_array` and
`decode_to_matched_dets_dict` take `enable_correlations` too.

Not there yet: NetworkX and rustworkx graphs, `draw`, `add_noise`, and queries of single
edges (`edges()` lists them all). See the [changelog](https://github.com/durmusgulbahar/rust_matching/blob/main/CHANGELOG.md).

## Speed

Decoding time against PyMatching 2.4, one thread, plain and correlated, for surface and
repetition codes (336 measurements on an Apple M3, two Linux x86-64 machines and one Linux
ARM64 machine): 0.76 times on average, from 0.40 to 1.03. It was slower in 2 of them, by at
most 3%. Predictions were identical in all of them.
[Method and results](https://github.com/durmusgulbahar/rust_matching#performance).

## sinter

```python
import sinter
import rust_matching

stats = sinter.collect(
    num_workers=8,
    tasks=tasks,
    decoders=["rust_matching"],  # or "rust_matching_correlated"
    custom_decoders=rust_matching.sinter_decoders(),
    max_shots=1_000_000,
)
```

## Building

From the repository, with Rust installed and [maturin](https://www.maturin.rs/):

```bash
cd python
pip install maturin
maturin develop --release    # into the active virtual environment
pip install pytest stim sinter pymatching==2.4.0
pytest tests                 # compared with PyMatching 2.4
```

## Credit

Derived from PyMatching (Copyright 2022 PyMatching Contributors, Apache License 2.0).
Please cite PyMatching's paper: O. Higgott and C. Gidney, "Sparse Blossom: correcting a
million errors per core second with minimum-weight matching", Quantum 9, 1600 (2025).
