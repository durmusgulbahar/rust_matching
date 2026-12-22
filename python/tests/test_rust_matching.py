"""rust_matching's Python package against PyMatching 2.4: the same predictions, edges and
errors, through every input and output form, and as a sinter decoder."""

import platform
import sys

import numpy as np
import pymatching
import pytest
import sinter
import stim

import rust_matching

# PyMatching's macOS arm64 wheel fuses multiply-adds when merging parallel errors, so
# weights may differ there by a few ulps (see fuzz/diff_pymatching.py); Linux x86-64 is
# exact.
EXACT_WEIGHTS = not (sys.platform == "darwin" and platform.machine() == "arm64")


def circuit(task, d, p, rounds=None):
    return stim.Circuit.generated(task, distance=d, rounds=rounds or d,
                                  after_clifford_depolarization=p,
                                  before_measure_flip_probability=p,
                                  after_reset_flip_probability=p,
                                  before_round_data_depolarization=p)


CIRCUITS = [
    ("surface_code:rotated_memory_x", 5, 0.01),
    ("surface_code:rotated_memory_z", 7, 0.005),
    ("surface_code:unrotated_memory_x", 5, 0.008),
    ("repetition_code:memory", 11, 0.03),
]


def sample(c, shots, seed=7):
    dets, obs = c.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
    return dets, obs


def assert_weights(ours, theirs):
    if EXACT_WEIGHTS:
        np.testing.assert_array_equal(ours, theirs)
    else:
        np.testing.assert_allclose(ours, theirs, rtol=1e-12, atol=0)


@pytest.mark.parametrize("task,d,p", CIRCUITS)
@pytest.mark.parametrize("correlated", [False, True])
def test_batches_match_pymatching(task, d, p, correlated):
    c = circuit(task, d, p)
    dem = c.detector_error_model(decompose_errors=True)
    dets, _ = sample(c, 2000)
    pm = pymatching.Matching.from_detector_error_model(dem, enable_correlations=correlated)
    rm = rust_matching.Matching.from_detector_error_model(dem, enable_correlations=correlated)
    assert (rm.num_detectors, rm.num_nodes, rm.num_fault_ids, rm.num_edges) == (
        pm.num_detectors, pm.num_nodes, pm.num_fault_ids, pm.num_edges)
    want, want_w = pm.decode_batch(dets, return_weights=True, enable_correlations=correlated)
    got, got_w = rm.decode_batch(dets, return_weights=True, enable_correlations=correlated)
    np.testing.assert_array_equal(got, want)
    assert_weights(got_w, want_w)
    # Every input and output form gives the same predictions.
    packed = np.packbits(dets, axis=1, bitorder="little")
    want_packed = np.packbits(want, axis=1, bitorder="little")
    kw = dict(enable_correlations=correlated)
    np.testing.assert_array_equal(rm.decode_batch(dets, **kw), want)
    np.testing.assert_array_equal(rm.decode_batch(packed, bit_packed_shots=True, **kw), want)
    np.testing.assert_array_equal(
        rm.decode_batch(packed, bit_packed_shots=True, bit_packed_predictions=True, **kw),
        want_packed)
    np.testing.assert_array_equal(
        rm.decode_batch(dets.astype(np.uint8), bit_packed_predictions=True, **kw), want_packed)
    p2, w2 = rm.decode_batch(packed, bit_packed_shots=True, return_weights=True, **kw)
    np.testing.assert_array_equal(p2, want)
    np.testing.assert_array_equal(w2, got_w)
    # Single shots and edges.
    for s in dets[:200]:
        pred, w = rm.decode(s, return_weight=True, **kw)
        np.testing.assert_array_equal(pred, pm.decode(s, **kw))
        np.testing.assert_array_equal(rm.decode_to_edges_array(s, **kw),
                                      pm.decode_to_edges_array(s, **kw))


def test_graphs_built_edge_by_edge_match_pymatching():
    rng = np.random.default_rng(3)
    for case in range(60):
        n = int(rng.integers(3, 40))
        pm, rm = pymatching.Matching(), rust_matching.Matching()
        for _ in range(3 * n):
            u, v = (int(x) for x in rng.integers(0, n, 2))
            w = float(rng.choice([rng.integers(1, 10), rng.uniform(0.1, 5)]))
            ids = set(int(x) for x in rng.choice(6, int(rng.integers(0, 3)), replace=False))
            strategy = str(rng.choice(["independent", "smallest-weight", "replace", "keep-original"]))
            if rng.random() < 0.2:
                pm.add_boundary_edge(u, fault_ids=ids, weight=w, merge_strategy=strategy)
                rm.add_boundary_edge(u, fault_ids=ids, weight=w, merge_strategy=strategy)
            elif u != v:
                pm.add_edge(u, v, fault_ids=ids, weight=w, merge_strategy=strategy)
                rm.add_edge(u, v, fault_ids=ids, weight=w, merge_strategy=strategy)
        if rng.random() < 0.3:
            b = {int(x) for x in rng.choice(n, 2, replace=False)}
            pm.set_boundary_nodes(b)
            rm.set_boundary_nodes(b)
        assert (rm.num_nodes, rm.num_detectors, rm.num_edges) == (
            pm.num_nodes, pm.num_detectors, pm.num_edges), case
        # PyMatching undercounts observables a merge brings in (see the Rust tests).
        assert rm.num_fault_ids >= pm.num_fault_ids
        width = pm.num_fault_ids
        for _ in range(30):
            s = (rng.random(pm.num_nodes) < 0.2).astype(np.uint8)
            try:
                want = pm.decode(s, return_weight=True)
            except ValueError:
                with pytest.raises(ValueError):
                    rm.decode(s)
                continue
            got = rm.decode(s, return_weight=True)
            np.testing.assert_array_equal(got[0][:width], want[0])
            assert got[1] == pytest.approx(want[1], rel=1e-12)
            np.testing.assert_array_equal(rm.decode_to_edges_array(s), pm.decode_to_edges_array(s))


def test_more_than_64_observables():
    rng = np.random.default_rng(5)
    pm, rm = pymatching.Matching(), rust_matching.Matching()
    n = 30
    for u in range(n - 1):
        ids = {int(rng.integers(0, 200))}
        w = float(rng.uniform(0.5, 3))
        pm.add_edge(u, u + 1, fault_ids=ids, weight=w)
        rm.add_edge(u, u + 1, fault_ids=ids, weight=w)
    pm.add_boundary_edge(0, fault_ids={199}, weight=1.5)
    rm.add_boundary_edge(0, fault_ids={199}, weight=1.5)
    assert rm.num_fault_ids == pm.num_fault_ids == 200
    shots = (rng.random((300, n)) < 0.15).astype(np.uint8)
    np.testing.assert_array_equal(rm.decode_batch(shots), pm.decode_batch(shots))
    packed = np.packbits(shots, axis=1, bitorder="little")
    np.testing.assert_array_equal(
        rm.decode_batch(packed, bit_packed_shots=True, bit_packed_predictions=True),
        pm.decode_batch(packed, bit_packed_shots=True, bit_packed_predictions=True))
    with pytest.raises(ValueError, match="weight"):
        rm.decode(shots[0], return_weight=True)


def test_errors_are_value_errors():
    m = rust_matching.Matching()
    m.add_edge(0, 1, fault_ids=0, weight=1.0)
    with pytest.raises(ValueError, match="already exists"):
        m.add_edge(1, 0)
    with pytest.raises(ValueError, match="merge_strategy"):
        m.add_edge(1, 2, merge_strategy="bogus")
    with pytest.raises(ValueError, match="No perfect matching"):
        m.decode([1, 0])
    with pytest.raises(ValueError, match="line 1"):
        rust_matching.Matching.from_detector_error_model("bogus D0")
    with pytest.raises(ValueError, match="enable_correlations"):
        rust_matching.Matching.from_detector_error_model("error(0.1) D0 D1").decode(
            [1, 1], enable_correlations=True)
    assert "2 detectors" in repr(m)
    assert m.edges() == [(0, 1, {"fault_ids": {0}, "weight": 1.0, "error_probability": -1.0})]


@pytest.mark.parametrize("correlated", [False, True])
def test_sinter_decoder_matches_pymatching(tmp_path, correlated):
    c = circuit("surface_code:rotated_memory_x", 5, 0.01)
    dem = c.detector_error_model(decompose_errors=True)
    dets, _ = sample(c, 3000, seed=11)
    packed = np.packbits(dets, axis=1, bitorder="little")
    name = "rust_matching_correlated" if correlated else "rust_matching"
    decoder = rust_matching.sinter_decoders()[name]
    got = decoder.compile_decoder_for_dem(dem=dem).decode_shots_bit_packed(
        bit_packed_detection_event_data=packed)
    pm = pymatching.Matching.from_detector_error_model(dem, enable_correlations=correlated)
    want = pm.decode_batch(packed, bit_packed_shots=True, bit_packed_predictions=True,
                           enable_correlations=correlated)
    np.testing.assert_array_equal(got, want)
    # The file interface sinter falls back to.
    dem_path, shots_path, out_path = tmp_path / "m.dem", tmp_path / "s.b8", tmp_path / "o.b8"
    dem.to_file(dem_path)
    packed.tofile(shots_path)
    decoder.decode_via_files(num_shots=len(dets), num_dets=dem.num_detectors,
                             num_obs=dem.num_observables, dem_path=dem_path,
                             dets_b8_in_path=shots_path, obs_predictions_b8_out_path=out_path,
                             tmp_dir=tmp_path)
    np.testing.assert_array_equal(np.fromfile(out_path, dtype=np.uint8).reshape(want.shape), want)


def test_sinter_collect_runs():
    tasks = [sinter.Task(circuit=circuit("surface_code:rotated_memory_x", d, 0.005),
                         json_metadata={"d": d}) for d in (3, 5)]
    stats = sinter.collect(num_workers=2, tasks=tasks, decoders=["rust_matching"],
                           custom_decoders=rust_matching.sinter_decoders(), max_shots=2000,
                           max_errors=100)
    assert sorted(s.json_metadata["d"] for s in stats) == [3, 5]
    assert all(s.shots >= 2000 and s.decoder == "rust_matching" for s in stats)


def test_nonzero_entries_are_events_in_every_dtype():
    m = rust_matching.Matching.from_detector_error_model("error(0.1) D0 L0\nerror(0.1) D1 L1")
    for value, dtype in [(256, np.int64), (512, np.uint16), (-256, np.int32), (0.5, float),
                         (True, bool), (1, np.uint8)]:
        row = np.array([value, 0], dtype=dtype)
        assert m.decode(row).tolist() == [1, 0], (value, dtype)
        assert m.decode_batch(np.array([row, row[::-1]])).tolist() == [[1, 0], [0, 1]]
        assert m.decode_to_edges_array(row).tolist() == [[0, -1]]


def test_batches_too_large_to_return_are_refused():
    m = rust_matching.Matching.from_detector_error_model("error(0.1) D0 L1048575")
    for packed_in in [False, True]:
        for packed_out in [False, True]:
            shots = np.zeros((1 << 14, 1), dtype=np.uint8)
            with pytest.raises(ValueError, match="smaller batches"):
                m.decode_batch(shots, bit_packed_shots=packed_in,
                               bit_packed_predictions=packed_out)
