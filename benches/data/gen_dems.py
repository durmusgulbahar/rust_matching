"""Writes the detector error models the benchmarks decode: rotated surface code memory
experiments (Stim's `surface_code:rotated_memory_x`, d rounds, uniform circuit noise p),
with errors decomposed for matching. Run from the repository root with stim 1.16.0:

    python benches/data/gen_dems.py
"""
import gzip

import stim

CONFIGS = [(5, 0.001), (9, 0.001), (13, 0.001), (17, 0.001), (21, 0.001), (9, 0.01), (21, 0.005)]


def circuit(d, p):
    return stim.Circuit.generated(
        "surface_code:rotated_memory_x",
        distance=d,
        rounds=d,
        after_clifford_depolarization=p,
        before_measure_flip_probability=p,
        after_reset_flip_probability=p,
        before_round_data_depolarization=p,
    )


if __name__ == "__main__":
    for d, p in CONFIGS:
        dem = circuit(d, p).detector_error_model(decompose_errors=True)
        path = f"benches/data/surface_d{d}_p{p}.dem.gz"
        # mtime=0: the same bytes on every run.
        with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as f:
            f.write(str(dem).encode())
        print(path, dem.num_detectors, "detectors")
