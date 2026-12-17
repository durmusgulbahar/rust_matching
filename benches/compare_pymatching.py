"""rust_matching against PyMatching on the same shots and machine.

For each surface code memory experiment of `benches/data/gen_dems.py`, Stim samples the
shots once; both decoders decode them, one thread each, plain and correlated. The script
checks the predictions are identical and prints the time per shot. Run from the
repository root, with stim 1.16.0 and pymatching 2.4.0:

    python benches/compare_pymatching.py [--shots-scale 1.0]

Times are the best of 3 runs. For more (noise sweeps, other codes, memory, latency,
threads), see `benches/detailed.py`. PyMatching's covers `decode_batch` on bit-packed shots;
rust_matching's covers unpacking and decoding (`examples/decode_shots.rs`).
"""
import argparse
import json
import os
import platform
import subprocess
import sys
import tempfile
import time

import numpy as np
import pymatching
import stim

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from data.gen_dems import CONFIGS, circuit  # noqa: E402

SHOTS = {5: 20_000, 9: 10_000, 13: 5_000, 17: 2_000, 21: 2_000}


def rust(binary, dem_path, shots_path, detectors, out_path, correlated):
    args = [binary, dem_path, shots_path, str(detectors), out_path]
    if correlated:
        args.append("correlated")
    out = subprocess.run(args, check=True, capture_output=True, text=True).stdout
    seconds = json.loads(out)["decode_s"][0]
    with open(out_path) as f:
        return seconds, np.array([int(line) for line in f], dtype=np.uint64)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shots-scale", type=float, default=1.0)
    args = ap.parse_args()
    subprocess.run(["cargo", "build", "--release", "--quiet", "--example", "decode_shots"], check=True)
    binary = os.path.join("target", "release", "examples", "decode_shots")
    print(f"{platform.machine()} {platform.system()}, Python {platform.python_version()}, "
          f"stim {stim.__version__}, pymatching {pymatching.__version__}")
    print("| d | p | shots | mode | PyMatching µs/shot | rust_matching µs/shot | ratio | identical |")
    print("|---|---|---|---|---|---|---|---|")
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for d, p in CONFIGS:
            c = circuit(d, p)
            dem = c.detector_error_model(decompose_errors=True)
            shots = max(1, int(SHOTS[d] * args.shots_scale * (0.1 if p >= 0.005 else 1)))
            dets, _ = c.compile_detector_sampler(seed=2026).sample(
                shots, separate_observables=True, bit_packed=True)
            dem_path, shots_path, out_path = (os.path.join(tmp, n) for n in ("m.dem", "s.b8", "o.txt"))
            with open(dem_path, "w") as f:
                f.write(str(dem))
            dets.tofile(shots_path)
            for correlated in (False, True):
                m = pymatching.Matching.from_detector_error_model(dem, enable_correlations=correlated)
                m.decode_batch(dets[:1], bit_packed_shots=True, enable_correlations=correlated)
                best_pm = best_rs = float("inf")
                for _ in range(3):
                    t = time.perf_counter()
                    pred = m.decode_batch(dets, bit_packed_shots=True, enable_correlations=correlated)
                    best_pm = min(best_pm, time.perf_counter() - t)
                    seconds, ours = rust(binary, dem_path, shots_path, dem.num_detectors, out_path, correlated)
                    best_rs = min(best_rs, seconds)
                theirs = (pred.astype(np.uint64) << np.arange(pred.shape[1], dtype=np.uint64)).sum(axis=1)
                same = np.array_equal(theirs, ours)
                failures += not same
                pm_us, rs_us = best_pm / shots * 1e6, best_rs / shots * 1e6
                print(f"| {d} | {p} | {shots} | {'correlated' if correlated else 'plain'} | "
                      f"{pm_us:.2f} | {rs_us:.2f} | {rs_us / pm_us:.2f} | {'yes' if same else 'NO'} |",
                      flush=True)
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
