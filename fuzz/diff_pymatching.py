"""Differential test against PyMatching 2.4: random cases, compared shot by shot.

    cargo build --release --example diff_pymatching
    python -I fuzz/diff_pymatching.py --cases 2000 --seed 1

Needs `stim`, `pymatching` and `numpy`. Each case is built in PyMatching and in
rust_matching (`examples/diff_pymatching.rs`, fed one JSON line per case). Then every shot
is decoded by both and compared exactly:

- the predicted observables and the solution weight (the same double, bit for bit);
- the solution edges, in PyMatching's order;
  (PyMatching reads a model through Stim's text, with probabilities rounded to 16
  digits; rust_matching is given that same text);
- the matched pairs of detection events, in PyMatching's order, or the refusal of graphs
  with negative weights;
- with correlations, the correlated prediction, weight and edges;
- failures: a model or an edge one refuses, the other must refuse; a syndrome with no
  perfect matching must fail in both.

Case families:
- "qec": Stim's generated circuits (repetition, rotated and unrotated surface codes),
  random distance, rounds and noise, with `repeat` blocks left in the model (the text
  PyMatching reads); shots sampled by Stim; half of them with correlations.
- "dem": random models: up to 64 observables, probabilities above and at 0.5 and tiny
  ones, hyperedges (ignored), separators, `shift_detectors`, `repeat` blocks. Half are
  decomposed into graphlike parts and loaded with correlations.
- "graph": graphs built edge by edge: integral, float and log-likelihood weights, weights
  near and above the 2^24 - 1 limit, every merge strategy, boundary nodes, observables
  up to 63.
- "many": random models and graphs as above with 65 to 300 observables, where both
  decoders read the prediction off the solution's edges (rust_matching's
  `decode_to_observables_with_weight`).

Shots are half uniformly random syndromes (many have no perfect matching) and half made
by flipping random edges. A failing case is written to fuzz/failures/ for replay.

Platforms: PyMatching's macOS arm64 wheel is compiled with clang, which fuses
`p1 * (1 - p2) + p2 * (1 - p1)` into an FMA when parallel errors are merged; its Linux
x86-64 wheel does not, and matches rust_matching (which never fuses) bit for bit. So on
macOS arm64 a weight that differs by at most a few ulps, with everything else equal, is
counted as "fma" rather than a failure. Linux x86-64 is the exact reference.
"""

import argparse
import json
import math
import os
import platform
import random
import subprocess
import sys
import warnings

import numpy as np
import pymatching
import stim

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BINARY = os.path.join(ROOT, "target", "release", "examples", "diff_pymatching")
STRATEGIES = ["disallow", "independent", "smallest-weight", "keep-original", "replace"]
LIMIT = 2**24 - 1
# PyMatching's macOS arm64 build fuses multiply-adds (see the module docstring).
FMA_PLATFORM = sys.platform == "darwin" and platform.machine() == "arm64"
FMA_ULPS = 8


def first_line(e):
    return str(e).strip().splitlines()[0]


def mask(bits):
    return sum(1 << i for i, b in enumerate(bits) if b)


def edges(arr):
    return [[int(a), int(b)] for a, b in arr]


# ---------------------------------------------------------------- case generation


def qec_case(rng):
    task = rng.choice(["repetition_code:memory", "surface_code:rotated_memory_x",
                       "surface_code:rotated_memory_z", "surface_code:unrotated_memory_x",
                       "surface_code:unrotated_memory_z"])
    d = rng.choice([3, 3, 5, 5, 7, 9] if task.startswith("surface") else [3, 5, 9, 15, 25])
    rounds = rng.randint(1, d + 3)
    noise = {k: rng.choice([0, rng.uniform(1e-4, 0.03)]) for k in
             ["after_clifford_depolarization", "after_reset_flip_probability",
              "before_measure_flip_probability", "before_round_data_depolarization"]}
    noise["after_clifford_depolarization"] = rng.uniform(1e-4, 0.03)
    c = stim.Circuit.generated(task, distance=d, rounds=rounds, **noise)
    dem = c.detector_error_model(decompose_errors=True)
    shots = rng.randint(20, 60)
    dets = c.compile_detector_sampler(seed=rng.randrange(2**32)).sample(shots)
    syndromes = [[int(i) for i in np.flatnonzero(s)] for s in dets]
    name = f"{task} d={d} r={rounds}"
    return {"kind": "dem", "name": name, "text": str(dem), "correlations": rng.random() < 0.5,
            "shots": syndromes}


def random_probability(rng, at_most_half=False):
    if at_most_half:
        return rng.choice([rng.uniform(0.001, 0.2), rng.uniform(0.001, 0.5), 0.5,
                           10 ** rng.uniform(-15, -3)])
    return rng.choice([rng.uniform(0.001, 0.2), rng.uniform(0.001, 0.49), rng.uniform(0.5, 0.8),
                       0.5, 10 ** rng.uniform(-15, -3), rng.uniform(0.001, 0.1)])


def random_error(rng, n, num_obs, graphlike, at_most_half=False):
    parts = []
    for _ in range(rng.choice([1, 1, 1, 2, 3])):
        k = rng.choice([1, 2, 2] if graphlike else [0, 1, 1, 2, 2, 2, 3])
        dets = sorted(rng.sample(range(n), min(k, n)))
        obs = sorted(rng.sample(range(num_obs), min(num_obs, rng.choice([0, 0, 1, 2]))))
        if not dets and not obs:
            obs = [0] if num_obs else []
            dets = dets or [rng.randrange(n)]
        parts.append(" ".join([f"D{d}" for d in dets] + [f"L{o}" for o in obs]))
    return f"error({random_probability(rng, at_most_half)!r}) " + " ^ ".join(parts)


def dem_case(rng, many=False):
    n = rng.choice([rng.randint(2, 12), rng.randint(10, 60), rng.randint(50, 200)])
    num_obs = rng.choice([65, 100, 300]) if many else rng.choice([1, 2, 4, 8, 64])
    graphlike = rng.random() < 0.5
    correlations = graphlike and rng.random() < 0.7
    # Correlated matching refuses errors above 0.5: keep a few cases that test the refusal.
    half = correlations and rng.random() < 0.9
    lines = []
    for _ in range(rng.randint(n, 3 * n)):
        lines.append(random_error(rng, n, num_obs, graphlike, half))
    if rng.random() < 0.3:  # a repeat block with shifts
        k = rng.randint(2, 6)
        body = [random_error(rng, 4, num_obs, graphlike, half) for _ in range(rng.randint(1, 4))]
        lines.append(f"repeat {rng.randint(1, 4)} {{\n" + "\n".join("    " + b for b in body)
                     + f"\n    shift_detectors {k}\n}}")
    if rng.random() < 0.2:
        lines.insert(rng.randrange(len(lines)), f"shift_detectors {rng.randint(1, 5)}")
    if num_obs >= 64:
        lines.append(f"error(0.01) D{rng.randrange(n)} L{num_obs - 1}")
    # PyMatching reads a model through Stim's text, which prints probabilities with 16
    # significant digits: give rust_matching that same text.
    text = str(stim.DetectorErrorModel("\n".join(lines)))
    return {"kind": "dem", "name": f"{'many' if many else 'dem'} n={n} obs={num_obs}", "text": text,
            "correlations": correlations, "shots": None}


def random_weight(rng, mode):
    if mode == "integral":
        return float(rng.choice([rng.randint(1, 12), rng.randint(-4, 12), 0, rng.randint(1, 1000)]))
    if mode == "float":
        return rng.choice([rng.uniform(0.05, 10), rng.uniform(-5, 10), rng.uniform(1e-3, 1e6)])
    if mode == "extreme":
        return rng.choice([float(LIMIT), float(LIMIT - 1), -float(LIMIT), rng.uniform(1, LIMIT),
                           rng.uniform(-LIMIT, LIMIT), 1e-9, float(LIMIT + 1), rng.uniform(0.5, 2)])
    p = rng.uniform(0.001, 0.6)
    return math.log((1 - p) / p)


def graph_case(rng, many=False):
    n = rng.choice([rng.randint(2, 30), rng.randint(20, 300)])
    mode = rng.choice(["integral", "float", "probability", "extreme"])
    ops = []
    for _ in range(rng.randint(1, 3 * n)):
        boundary = rng.random() < 0.25
        u, v = rng.randrange(n), rng.randrange(n)
        if not boundary and u == v:
            v = (u + 1) % n
        obs = sorted(rng.sample(range(8), rng.choice([0, 0, 1, 1, 2])))
        if rng.random() < 0.05:
            obs = [rng.randint(8, 63)]
        if many and rng.random() < 0.3:
            obs = sorted(rng.sample(range(300), rng.choice([1, 2, 3])))
        p = rng.uniform(0.001, 0.6) if mode == "probability" and rng.random() < 0.8 else -1.0
        ops.append({"kind": "boundary" if boundary else "edge", "u": u, "v": v,
                    "weight": random_weight(rng, mode), "observables": obs, "probability": p,
                    "strategy": rng.choice(STRATEGIES)})
    boundary = []
    if rng.random() < 0.3:
        boundary = sorted(rng.sample(range(n), rng.randint(1, max(1, n // 4))))
    if many:  # past 64 observables in any case
        ops.append({"kind": "edge", "u": n, "v": n + 1, "weight": 1.0, "observables": [299],
                    "probability": -1.0, "strategy": "disallow"})
    return {"kind": "graph", "name": f"{'many' if many else 'graph'} n={n} {mode}", "ops": ops, "boundary": boundary,
            "shots": None}


def random_syndromes(rng, m, n, count):
    """Half uniformly random syndromes, half made by flipping random edges."""
    graph_edges = [(u, v) for u, v, _ in m.edges()]
    out = []
    for k in range(count):
        q = rng.choice([0.02, 0.05, 0.15, 0.3, 0.5])
        s = [0] * n
        if k % 2 == 0 or not graph_edges:
            s = [1 if rng.random() < q else 0 for _ in range(n)]
        else:
            for u, v in graph_edges:
                if rng.random() < q:
                    for x in (u, v):
                        if x is not None and x < n:
                            s[x] ^= 1
        out.append([i for i, b in enumerate(s) if b])
    return out


# ---------------------------------------------------------------- PyMatching side


def build_pymatching(case):
    """(matching, op_errors) or raises ValueError. op_errors: per op, '' or the error."""
    if case["kind"] == "dem":
        dem = stim.DetectorErrorModel(case["text"])
        return pymatching.Matching.from_detector_error_model(
            dem, enable_correlations=case["correlations"]), []
    m = pymatching.Matching()
    op_errors = []
    for op in case["ops"]:
        kw = dict(fault_ids=set(op["observables"]), weight=op["weight"],
                  error_probability=op["probability"], merge_strategy=op["strategy"])
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                if op["kind"] == "boundary":
                    m.add_boundary_edge(op["u"], **kw)
                else:
                    m.add_edge(op["u"], op["v"], **kw)
            op_errors.append("")
        except ValueError as e:
            op_errors.append(first_line(e))
    if case["boundary"]:
        m.set_boundary_nodes(set(case["boundary"]))
    return m, op_errors


def decode_pymatching(m, events, correlated):
    s = np.zeros(max(m.num_nodes, m.num_detectors), dtype=np.uint8)
    for e in events:
        if e >= len(s):
            return {"error": "out of range"}
        s[e] = 1
    try:
        pred, w = m.decode(s, return_weight=True)
    except ValueError as e:
        return {"error": first_line(e)}
    out = {"obs": mask(pred), "weight": float(w), "edges": edges(m.decode_to_edges_array(s))}
    try:
        out["pairs"] = edges(m.decode_to_matched_dets_array(s))
    except ValueError as e:  # negative weights
        out["pairs"] = first_line(e)
    if correlated:
        pred, w = m.decode(s, return_weight=True, enable_correlations=True)
        out.update(cobs=mask(pred), cweight=float(w),
                   cedges=edges(m.decode_to_edges_array(s, enable_correlations=True)))
    return out


# ---------------------------------------------------------------- comparison


def close_in_ulps(a, b):
    return a == b or (math.isfinite(a) and math.isfinite(b)
                      and abs(a - b) <= FMA_ULPS * math.ulp(max(abs(a), abs(b))))


def compare(case, m, op_errors, theirs):
    """(differences, fma): differences is empty when the case agrees; fma counts weights
    within a few ulps on the platform where PyMatching fuses multiply-adds."""
    diffs = []
    fma = 0
    if case["kind"] == "graph":
        for i, (op, pe, re_) in enumerate(zip(case["ops"], op_errors, theirs["op_errors"])):
            heavy = abs(op["weight"]) > LIMIT  # PyMatching warns and skips; Rust refuses
            if heavy:
                if not re_:
                    diffs.append(f"op {i}: weight {op['weight']} accepted")
            elif bool(pe) != bool(re_):
                diffs.append(f"op {i}: PyMatching {pe!r}, rust_matching {re_!r}")
    if theirs["num_nodes"] != m.num_nodes:
        diffs.append(f"num_nodes {theirs['num_nodes']} vs {m.num_nodes}")
    # PyMatching does not count observables a merge brings in (see the tests); compare the
    # ones it reports.
    seen = (1 << m.num_fault_ids) - 1
    if theirs["num_observables"] < m.num_fault_ids:
        diffs.append(f"num_observables {theirs['num_observables']} < {m.num_fault_ids}")
    correlated = case["kind"] == "dem" and case["correlations"]
    many = m.num_fault_ids > 64
    for events, ours in zip(case["shots"], theirs["shots"]):
        if many and "error" not in ours:
            # The prediction comes as a list of observables.
            ours = dict(ours, obs=sum(1 << k for k in ours["obs"]))
            if "cobs" in ours:
                ours["cobs"] = sum(1 << k for k in ours["cobs"])
        pm = decode_pymatching(m, events, correlated)
        if "error" in pm or "error" in ours:
            if ("error" in pm) != ("error" in ours):
                diffs.append(f"events {events}: PyMatching {pm.get('error')}, rust_matching {ours.get('error')}")
            continue
        for key in ["obs", "cobs"]:
            if key in pm and (ours[key] & seen) != pm[key]:
                diffs.append(f"events {events}: {key} {ours[key]} vs {pm[key]}")
        for key in ["weight", "cweight"]:
            if key in pm and ours[key] != pm[key]:
                if FMA_PLATFORM and close_in_ulps(ours[key], pm[key]):
                    fma += 1
                else:
                    diffs.append(f"events {events}: {key} {ours[key]!r} vs {pm[key]!r}")
        for key in ["edges", "cedges", "pairs"]:
            if key in pm and ours[key] != pm[key]:
                diffs.append(f"events {events}: {key} {ours[key]} vs {pm[key]}")
        if len(diffs) > 5:
            break
    return diffs, fma


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", type=int, default=500)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--families", default="qec,dem,graph,many")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    families = args.families.split(",")
    def many_case(rng):
        return dem_case(rng, many=True) if rng.random() < 0.5 else graph_case(rng, many=True)

    makers = {"qec": qec_case, "dem": dem_case, "graph": graph_case, "many": many_case}
    rust = subprocess.Popen([BINARY], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    stats = {f: {"cases": 0, "refused": 0, "shots": 0, "no_matching": 0, "fma": 0, "failed": 0}
             for f in families}
    failures = []
    for i in range(args.cases):
        family = families[i % len(families)]
        case = makers[family](rng)
        st = stats[family]
        st["cases"] += 1
        try:
            m, op_errors = build_pymatching(case)
            build_error = None
        except ValueError as e:
            m, op_errors, build_error = None, [], first_line(e)
        if case["shots"] is None:
            n = max(m.num_nodes, m.num_detectors) if m is not None else 1
            case["shots"] = random_syndromes(rng, m, n, 30) if m is not None and n else [[]]
        rust.stdin.write(json.dumps(case) + "\n")
        rust.stdin.flush()
        theirs = json.loads(rust.stdout.readline())
        if build_error or theirs["build_error"]:
            st["refused"] += 1
            diffs = [] if (build_error and theirs["build_error"]) else [
                f"build: PyMatching {build_error!r}, rust_matching {theirs['build_error']!r}"]
        else:
            diffs, fma = compare(case, m, op_errors, theirs)
            st["fma"] += fma
            st["shots"] += len(case["shots"])
            st["no_matching"] += sum("error" in s for s in theirs["shots"])
        if diffs:
            st["failed"] += 1
            failures.append(case["name"])
            os.makedirs(os.path.join(ROOT, "fuzz", "failures"), exist_ok=True)
            path = os.path.join(ROOT, "fuzz", "failures", f"seed{args.seed}-case{i}.json")
            with open(path, "w") as f:
                json.dump({"case": case, "diffs": diffs}, f, indent=1)
            print(f"case {i} ({case['name']}): {len(diffs)} differences, see {path}\n  "
                  + "\n  ".join(diffs[:3]), flush=True)
    rust.stdin.close()
    rust.wait()
    for f, st in stats.items():
        print(f"{f}: {st['cases']} cases ({st['refused']} refused by both), {st['shots']} shots "
              f"({st['no_matching']} without a perfect matching), {st['fma']} fma weights, "
              f"{st['failed']} failed")
    print("OK" if not failures else f"FAILED: {len(failures)} cases")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
