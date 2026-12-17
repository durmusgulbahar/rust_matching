"""A detailed comparison of rust_matching and PyMatching on one machine.

Run from the repository root, with stim 1.16.0 and pymatching 2.4.0:

    python benches/detailed.py [--quick] [--out benches/results]

Writes a Markdown report and the raw numbers (JSON) to `--out`, named after the machine.
Measured:

1. **Decoding speed**:
   - codes: rotated surface code (d = 5..25, p = 0.0005..0.01), unrotated surface code,
     and repetition code up to d = 401;
   - for each, plain and correlated, the same Stim shots for both decoders;
   - the median of 5 repeats inside one process, with the spread ((max - min) / median);
   - predictions are checked identical, and the logical error rate is shown.
2. **Load time and memory**: from model text to a ready decoder (parse, build, first
   decode), and the peak memory of that process above an empty model's.
3. **Latency** (rust_matching only): per-shot time percentiles. PyMatching's
   `decode_batch` does not report them, and timing single calls from Python would
   measure Python.
4. **Threads** (rust_matching only): the shots split across threads, one decoder clone
   each. PyMatching's `decode_batch` is single-threaded.

Each decoder runs in its own process. Timing covers unpacking bit-packed shots and
decoding, in both decoders.
"""
import argparse
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
import time

import numpy as np
import pymatching
import stim

ROTATED = [(d, p) for d in (5, 9, 13, 17, 21, 25) for p in (0.0005, 0.001, 0.002, 0.005, 0.01)]
UNROTATED = [(d, p) for d in (5, 9, 13) for p in (0.001, 0.005)]
REPETITION = [(d, p) for d in (25, 101, 401) for p in (0.001, 0.01)]
FAMILIES = [
    ("rotated surface code", "surface_code:rotated_memory_x", ROTATED),
    ("unrotated surface code", "surface_code:unrotated_memory_x", UNROTATED),
    ("repetition code", "repetition_code:memory", REPETITION),
]
REPEATS = 5
TARGET_S = 0.4  # PyMatching's time per repeat, to choose the shot count
MEMORY_SHOTS = 200

PYMATCHING_CHILD = r"""
import json, sys, time
import numpy as np, pymatching, stim
dem_path, shots_path, detectors, out, mode, repeats = sys.argv[1:7]
correlated = mode == "correlated"
start = time.perf_counter()
dem = stim.DetectorErrorModel(open(dem_path).read())
m = pymatching.Matching.from_detector_error_model(dem, enable_correlations=correlated)
width = (int(detectors) + 7) // 8
m.decode_batch(np.zeros((1, width), dtype=np.uint8), bit_packed_shots=True,
               enable_correlations=correlated)
load_s = time.perf_counter() - start
shots = np.fromfile(shots_path, dtype=np.uint8).reshape(-1, width)
times = []
for _ in range(int(repeats)):
    start = time.perf_counter()
    pred = m.decode_batch(shots, bit_packed_shots=True, enable_correlations=correlated)
    times.append(time.perf_counter() - start)
masks = (pred.astype(np.uint64) << np.arange(pred.shape[1], dtype=np.uint64)).sum(axis=1)
np.savetxt(out, masks, fmt="%d")
result = {"load_s": load_s, "decode_s": times}
try:  # Linux: this process's peak memory; ru_maxrss would carry over the parent's.
    with open("/proc/self/status") as f:
        kb = next(int(l.split()[1]) for l in f if l.startswith("VmHWM:"))
    result["peak_rss_bytes"] = kb * 1024
except OSError:
    pass
print(json.dumps(result))
"""


def run_child(args):
    """Runs a decoder process: its JSON output and peak memory in bytes."""
    p = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out, err = p.stdout.read(), p.stderr.read()
    _, status, usage = os.wait4(p.pid, 0)
    p.returncode = os.waitstatus_to_exitcode(status)
    if p.returncode != 0:
        raise RuntimeError(f"{args[0]} failed: {err[-500:]}")
    result = json.loads(out)
    # On Linux, ru_maxrss carries the parent's peak over across exec: the child reports its
    # own (VmHWM). On macOS, ru_maxrss (bytes) is the child's.
    rss = result.get("peak_rss_bytes", usage.ru_maxrss)
    return result, rss


class Bench:
    def __init__(self, tmp, binary):
        self.tmp, self.binary = tmp, binary
        self.path = lambda name: os.path.join(tmp, name)

    def pymatching(self, detectors, mode, repeats, shots_file="s.b8"):
        return run_child([sys.executable, "-I", "-c", PYMATCHING_CHILD, self.path("m.dem"),
                          self.path(shots_file), str(detectors), self.path("pm.txt"), mode,
                          str(repeats)])

    def rust(self, detectors, mode, repeats, shots_file="s.b8", extra=()):
        args = [self.binary, self.path("m.dem"), self.path(shots_file), str(detectors),
                self.path("rs.txt"), mode, "--repeats", str(repeats), *extra]
        return run_child(args)

    def predictions(self, name):
        return np.loadtxt(self.path(name), dtype=np.uint64, ndmin=1)


def circuit(kind, d, p):
    noise = dict(after_clifford_depolarization=p, before_measure_flip_probability=p,
                 after_reset_flip_probability=p, before_round_data_depolarization=p)
    return stim.Circuit.generated(kind, distance=d, rounds=d, **noise)


def median(xs):
    return float(np.median(xs))


def spread(xs):
    return (max(xs) - min(xs)) / median(xs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="fewer configurations and repeats")
    ap.add_argument("--out", default="benches/results")
    args = ap.parse_args()
    global REPEATS, TARGET_S
    families = FAMILIES
    if args.quick:
        REPEATS, TARGET_S = 3, 0.15
        families = [(n, k, [c for c in cs if c[0] in (5, 13, 21, 25, 101) and c[1] in (0.001, 0.005, 0.01)])
                    for n, k, cs in FAMILIES]

    subprocess.run(["cargo", "build", "--release", "--quiet", "--example", "decode_shots"], check=True)
    binary = os.path.abspath(os.path.join("target", "release", "examples", "decode_shots"))
    env = {
        "machine": platform.machine(), "system": platform.system(),
        "processor": platform.processor(), "cpus": os.cpu_count(),
        "python": platform.python_version(), "stim": stim.__version__,
        "pymatching": pymatching.__version__, "date": time.strftime("%Y-%m-%d"),
        "rustc": subprocess.run(["rustc", "--version"], capture_output=True, text=True).stdout.strip(),
    }
    print(json.dumps(env), flush=True)
    results = {"env": env, "speed": [], "load": [], "latency": [], "threads": []}

    with tempfile.TemporaryDirectory() as tmp:
        bench = Bench(tmp, binary)
        # Memory of an empty model, subtracted from every measurement.
        with open(bench.path("m.dem"), "w") as f:
            f.write("error(0.1) D0 L0\n")
        np.zeros((1, 1), dtype=np.uint8).tofile(bench.path("one.b8"))
        base = {
            "pymatching": bench.pymatching(1, "plain", 1, "one.b8")[1],
            "rust": bench.rust(1, "plain", 1, "one.b8")[1],
        }

        for family, kind, configs in families:
            for d, p in configs:
                c = circuit(kind, d, p)
                dem = c.detector_error_model(decompose_errors=True)
                nd = dem.num_detectors
                with open(bench.path("m.dem"), "w") as f:
                    f.write(str(dem))
                # Shots for about TARGET_S of PyMatching time, from a 100-shot pilot.
                sampler = c.compile_detector_sampler(seed=2026)
                pilot, _ = sampler.sample(100, separate_observables=True, bit_packed=True)
                m = pymatching.Matching.from_detector_error_model(dem)
                m.decode_batch(pilot[:1], bit_packed_shots=True)
                t = time.perf_counter()
                m.decode_batch(pilot, bit_packed_shots=True)
                per_shot = max((time.perf_counter() - t) / 100, 1e-8)
                shots = int(min(100_000, max(200, TARGET_S / per_shot)))
                dets, obs = c.compile_detector_sampler(seed=2026).sample(
                    shots, separate_observables=True, bit_packed=True)
                dets.tofile(bench.path("s.b8"))
                dets[:MEMORY_SHOTS].tofile(bench.path("few.b8"))
                # The observables, already bit-packed (little-endian), as masks.
                truth = sum(obs[:, i].astype(np.uint64) << np.uint64(8 * i) for i in range(obs.shape[1]))

                for mode in ("plain", "correlated"):
                    pm, _ = bench.pymatching(nd, mode, REPEATS)
                    rs, _ = bench.rust(nd, mode, REPEATS)
                    a, b = bench.predictions("pm.txt"), bench.predictions("rs.txt")
                    row = {
                        "family": family, "d": d, "p": p, "mode": mode, "shots": shots,
                        "detectors": nd,
                        "pm_us": median(pm["decode_s"]) / shots * 1e6,
                        "rs_us": median(rs["decode_s"]) / shots * 1e6,
                        "pm_spread": spread(pm["decode_s"]), "rs_spread": spread(rs["decode_s"]),
                        "identical": bool(np.array_equal(a, b)),
                        "ler": float(np.mean(b != truth)),
                    }
                    results["speed"].append(row)
                    print(json.dumps(row), flush=True)
                    # Load time and memory, with few shots so they do not count.
                    pm, pm_rss = bench.pymatching(nd, mode, 1, "few.b8")
                    rs, rs_rss = bench.rust(nd, mode, 1, "few.b8")
                    results["load"].append({
                        "family": family, "d": d, "p": p, "mode": mode, "detectors": nd,
                        "pm_load_ms": pm["load_s"] * 1e3, "rs_load_ms": rs["load_s"] * 1e3,
                        "pm_mb": (pm_rss - base["pymatching"]) / 2**20,
                        "rs_mb": (rs_rss - base["rust"]) / 2**20,
                    })
                    if family.startswith("rotated") and d in (9, 17, 25) and p in (0.001, 0.005):
                        rs, _ = bench.rust(nd, mode, 1, extra=["--latency"])
                        results["latency"].append({"d": d, "p": p, "mode": mode, "shots": shots,
                                                   "ns": rs["latency_ns"]})
                    if family.startswith("rotated") and d == 21 and p in (0.001, 0.005):
                        for threads in (1, 2, 4, 8):
                            rs, _ = bench.rust(nd, mode, 3, extra=["--threads", str(threads)])
                            results["threads"].append({"d": d, "p": p, "mode": mode, "shots": shots,
                                                       "threads": threads,
                                                       "seconds": median(rs["decode_s"])})

    os.makedirs(args.out, exist_ok=True)
    name = f"{env['system']}-{env['machine']}".lower() + ("-quick" if args.quick else "")
    with open(os.path.join(args.out, name + ".json"), "w") as f:
        json.dump(results, f, indent=1)
    report = render(results)
    with open(os.path.join(args.out, name + ".md"), "w") as f:
        f.write(report)
    print(report)
    if not all(r["identical"] for r in results["speed"]):
        sys.exit(1)


def render(r):
    e = r["env"]
    out = [f"# rust_matching vs PyMatching: {e['system']} {e['machine']}", "",
           f"{e['date']}; {e['cpus']} CPUs; Python {e['python']}, stim {e['stim']}, "
           f"PyMatching {e['pymatching']}; {e['rustc']}. Made by `benches/detailed.py`.", "",
           "Times are medians of the repeats; *spread* is (max − min) / median of the slower "
           "decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is "
           "faster.", ""]
    speed = r["speed"]
    ratios = [s["rs_us"] / s["pm_us"] for s in speed]
    out += ["## Summary", "",
            f"- {len(speed)} measurements; predictions identical in "
            f"{sum(s['identical'] for s in speed)}.",
            f"- Ratio: geometric mean {math.exp(np.mean(np.log(ratios))):.2f}, "
            f"best {min(ratios):.2f}, worst {max(ratios):.2f}.", ""]
    for family in dict.fromkeys(s["family"] for s in speed):
        out += [f"## Decoding: {family}", "",
                "| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio "
                "| correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |",
                "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        rows = [s for s in speed if s["family"] == family]
        for plain, corr in zip(rows[::2], rows[1::2]):
            # No failure in N shots says the rate is below about 3/N, not that it is 0.
            ler = f"{plain['ler']:.2e}" if plain["ler"] else f"0 of {plain['shots']}"
            sp = max(plain["pm_spread"], plain["rs_spread"], corr["pm_spread"], corr["rs_spread"])
            out.append(
                f"| {plain['d']} | {plain['p']} | {plain['detectors']} | {plain['shots']} | "
                f"{ler} | {plain['pm_us']:.2f} | {plain['rs_us']:.2f} | "
                f"{plain['rs_us'] / plain['pm_us']:.2f} | {corr['pm_us']:.2f} | {corr['rs_us']:.2f} | "
                f"{corr['rs_us'] / corr['pm_us']:.2f} | {sp:.0%} | "
                f"{'yes' if plain['identical'] and corr['identical'] else 'NO'} |")
        out.append("")
    out += ["## Load time and memory", "",
            "From model text to a ready decoder. Memory: peak of the process above an empty "
            "model's. Shown at the lowest p of each code and distance; p changes them little.",
            "",
            "| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |",
            "|---|---|---|---|---|---|---|---|"]
    seen = set()
    for x in r["load"]:
        key = (x["family"], x["d"], x["mode"])
        if key in seen:
            continue
        seen.add(key)
        out.append(f"| {x['family']} | {x['d']} | {x['detectors']} | {x['mode']} | "
                   f"{x['pm_load_ms']:.1f} | {x['rs_load_ms']:.1f} | {x['pm_mb']:.1f} | {x['rs_mb']:.1f} |")
    out.append("")
    if r["latency"]:
        out += ["## Latency per shot (rust_matching)", "",
                "Rotated surface code, one thread. Microseconds.", "",
                "| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |",
                "|---|---|---|---|---|---|---|---|---|"]
        for x in r["latency"]:
            q = " | ".join(f"{v / 1e3:.1f}" for v in x["ns"])
            out.append(f"| {x['d']} | {x['p']} | {x['mode']} | {x['shots']} | {q} |")
        out.append("")
    if r["threads"]:
        out += ["## Threads (rust_matching)", "",
                "Rotated surface code d = 21: the shots split across threads, one decoder "
                "clone each. Median of 3.", "",
                "| p | mode | threads | shots/s | speedup |", "|---|---|---|---|---|"]
        for x in r["threads"]:
            one = next(y for y in r["threads"] if y["p"] == x["p"] and y["mode"] == x["mode"]
                       and y["threads"] == 1)
            out.append(f"| {x['p']} | {x['mode']} | {x['threads']} | "
                       f"{x['shots'] / x['seconds']:,.0f} | {one['seconds'] / x['seconds']:.2f} |")
        out.append("")
    return "\n".join(out)


if __name__ == "__main__":
    main()
