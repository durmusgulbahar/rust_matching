# rust_matching for Python

Python bindings of [rust_matching](../README.md): PyMatching 2's sparse blossom decoder in
Rust, with the same predictions and a PyMatching-compatible `Matching` class. Code written
for PyMatching ports by changing the import.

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
its text), `from_detector_error_model_file`, `add_edge`, `add_boundary_edge`,
`set_boundary_nodes`, `decode`, `decode_batch` (`bit_packed_shots`,
`bit_packed_predictions`, `return_weights`), `decode_to_edges_array`, `edges`, and
`enable_correlations` for two-pass correlated matching. Any number of observables. Errors
raise `ValueError`.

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

Not on PyPI yet. With [maturin](https://www.maturin.rs/):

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
