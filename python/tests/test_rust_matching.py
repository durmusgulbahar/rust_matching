"""rust_matching's Python package against PyMatching 2.4: the same predictions, edges and
errors, through every input and output form, and as a sinter decoder."""

import concurrent.futures
import copy
import multiprocessing
import pickle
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
    want, want_w = pm.decode_batch(shots, return_weights=True)
    got, got_w = rm.decode_batch(shots, return_weights=True)
    np.testing.assert_array_equal(got, want)
    np.testing.assert_allclose(got_w, want_w, rtol=1e-12)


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


@pytest.mark.parametrize("correlated", [False, True])
def test_shots_in_every_type_and_layout(correlated):
    """What users pass to `decode_batch`: the predictions and weights are PyMatching's."""
    circuit = stim.Circuit.generated(
        "surface_code:rotated_memory_x", distance=5, rounds=4, after_clifford_depolarization=0.01)
    dem = circuit.detector_error_model(decompose_errors=True)
    shots = circuit.compile_detector_sampler(seed=9).sample(300)  # bool
    theirs = pymatching.Matching.from_detector_error_model(dem, enable_correlations=correlated)
    want, want_weights = theirs.decode_batch(
        shots, return_weights=True, enable_correlations=correlated)
    ours = rust_matching.Matching.from_detector_error_model(dem, enable_correlations=correlated)
    wide = np.zeros((600, 2 * shots.shape[1]), dtype=np.uint8)
    wide[::2, 1::2] = shots
    forms = {
        "bool": shots,
        "uint8": shots.astype(np.uint8),
        "uint8, not only 1": shots.astype(np.uint8) * 254,
        "int64, a multiple of 256": shots.astype(np.int64) * 256,
        "float": shots * 0.5,
        "list": shots.tolist(),
        "columns first": np.asfortranarray(shots),
        "every second row and column": wide[::2, 1::2],
        "backwards in memory": shots[::-1, ::-1].copy()[::-1, ::-1],
    }
    for name, form in forms.items():
        got = ours.decode_batch(form, enable_correlations=correlated)
        np.testing.assert_array_equal(got, want, err_msg=name)
        got, weights = ours.decode_batch(form, return_weights=True, enable_correlations=correlated)
        np.testing.assert_array_equal(got, want, err_msg=name)
        np.testing.assert_allclose(weights, want_weights, rtol=1e-12, err_msg=name)
        one_by_one = [ours.decode(shot, enable_correlations=correlated) for shot in form[:50]]
        np.testing.assert_array_equal(one_by_one, want[:50], err_msg=name)


def test_shots_of_other_widths():
    """Boundary nodes may be left out or listed; an event on no node is an error."""
    m = rust_matching.Matching()
    for i in range(9):
        m.add_edge(i, i + 1, fault_ids={i})
    m.set_boundary_nodes({9})
    for cols in (9, 10):
        shots = np.zeros((2, cols), dtype=bool)
        shots[1, 8] = True
        for weights in (False, True):
            got = m.decode_batch(shots, return_weights=weights)
            got = got[0] if weights else got
            assert got.tolist() == [[0] * 9, [0] * 8 + [1]]
    shots = np.zeros((1, 12), dtype=bool)
    shots[0, 11] = True
    with pytest.raises(ValueError):
        m.decode_batch(shots)
    for empty in (np.zeros((0, 9), dtype=bool), np.zeros((0, 9))):
        assert m.decode_batch(empty).shape == (0, 9)
    assert m.decode_batch(np.zeros((3, 0), dtype=bool)).tolist() == [[0] * 9] * 3
    for wrong in (np.zeros(9, dtype=bool), np.zeros((1, 9, 1), dtype=bool)):
        with pytest.raises(ValueError, match="2D"):
            m.decode_batch(wrong)


@pytest.mark.parametrize("n", [1, 8, 9, 63, 64, 65])
def test_every_observable_is_reported(n):
    """Up to 64 observables are decoded as a mask, more as a list."""
    m = rust_matching.Matching(np.eye(n, dtype=np.uint8))
    shots = np.eye(n, dtype=bool)
    assert m.decode_batch(shots).tolist() == shots.tolist()
    assert m.decode_batch(shots, return_weights=True)[0].tolist() == shots.tolist()
    assert [m.decode(shot).tolist() for shot in shots] == shots.tolist()


def test_padding_of_packed_shots_is_ignored():
    m = rust_matching.Matching(np.eye(9, dtype=np.uint8))
    shots = np.array([[0b1, 0b1111_1110], [0, 0b1111_1111]], dtype=np.uint8)  # 7 bits too many
    want = [[1] + [0] * 8, [0] * 8 + [1]]
    assert m.decode_batch(shots, bit_packed_shots=True).tolist() == want
    got, weights = m.decode_batch(shots, bit_packed_shots=True, return_weights=True)
    assert got.tolist() == want and len(weights) == 2


@pytest.mark.parametrize("weights", [False, True])
def test_packed_shots_are_bytes_in_every_dtype(weights):
    """A packed byte holds eight detectors, whatever the type of the array."""
    m = rust_matching.Matching(np.eye(16, dtype=np.uint8))
    shots = np.array([[3, 0], [0, 255], [129, 64]], dtype=np.uint8)
    want = np.unpackbits(shots, axis=1, bitorder="little")

    def decode(x):
        got = m.decode_batch(x, bit_packed_shots=True, return_weights=weights)
        return got[0] if weights else got

    forms = [shots, shots.tolist(), np.asfortranarray(shots)]
    forms += [shots.astype(t) for t in (np.int16, np.uint16, np.int64, float, object)]
    for form in forms:
        np.testing.assert_array_equal(decode(form), want, err_msg=str(np.asarray(form).dtype))
    assert decode(np.array([[True, False]])).tolist() == [[1] + [0] * 15]  # the byte 1
    for bad in (256, 259, -1, -253, 2**40, 0.5, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="0 to 255"), np.errstate(invalid="ignore"):
            decode(np.array([[3, bad]]))


def test_boundary_nodes_past_the_limit_are_refused():
    m = rust_matching.Matching([[1, 1, 0], [0, 1, 1]])
    for bad in (1 << 24, 1 << 40, (1 << 64) - 1):
        with pytest.raises(ValueError, match="largest supported index"):
            m.set_boundary_nodes({0, bad})
        assert (m.num_nodes, m.num_detectors) == (3, 2)  # as before
    m.set_boundary_nodes({(1 << 24) - 1})
    assert m.num_nodes == 1 << 24


def test_long_columns_are_counted():
    """One column flipping 100,000 observables, repeated: 100 KB in, 13 TB out."""
    faults = np.ones((100_000, 1), dtype=np.uint8)
    h = np.ones((1, 1), dtype=np.uint8)
    with pytest.raises(ValueError, match="to add"):
        rust_matching.Matching(h, faults_matrix=faults, repetitions=16_000_000)
    assert rust_matching.Matching(h, faults_matrix=faults, repetitions=2).num_fault_ids == 100_000


def test_one_matching_in_many_threads():
    """As with PyMatching, whose calls hold the GIL: threads wait for each other, and
    settings of one call do not reach another."""
    c = circuit("surface_code:rotated_memory_x", 7, 0.01)
    dem = c.detector_error_model(decompose_errors=True)
    dets, _ = sample(c, 1500)
    calls = [dict(), dict(enable_correlations=True),
             dict(enable_correlations=True, reweighting_strength=0.3)]
    work = [(name, kw) for kw in calls for name in ("batch", "weights", "one", "edges")]

    def run(m, name, kw):
        if name == "batch":
            return m.decode_batch(dets, **kw).tolist()
        if name == "weights":
            return m.decode_batch(dets, return_weights=True, **kw)[1].tolist()
        if name == "one":
            return [m.decode(shot, return_weight=True, **kw)[1] for shot in dets[:300]]
        return [m.decode_to_edges_array(shot, **kw).tolist() for shot in dets[:300]]

    def new():
        return rust_matching.Matching.from_detector_error_model(dem, enable_correlations=True)

    want = [run(new(), *w) for w in work]
    assert want[5] != want[9]  # the strength matters here
    shared = new()
    with concurrent.futures.ThreadPoolExecutor(len(work)) as pool:
        got = [pool.submit(run, shared, *w) for w in work * 3]
        counts = [pool.submit(lambda: (shared.num_edges, len(shared.edges()), repr(shared)))
                  for _ in range(20)]
        assert [f.result() for f in got] == want * 3
        assert len({f.result() for f in counts}) == 1


def test_shots_may_use_the_same_matching():
    """Arrays are read before the graph is locked: this must not wait for itself."""
    m = rust_matching.Matching(np.eye(3, dtype=np.uint8))

    class Shots:
        def __init__(self, x):
            self.x = np.array(x)

        def __array__(self, dtype=None, copy=None):
            assert m.decode([0, 1, 0]).tolist() == [0, 1, 0]
            return self.x

    assert m.decode(Shots([1, 0, 0])).tolist() == [1, 0, 0]
    assert m.decode_batch(Shots([[1, 0, 0]])).tolist() == [[1, 0, 0]]
    assert m.decode_to_edges_array(Shots([1, 0, 0])).tolist() == [[0, -1]]
    assert m.decode_to_matched_dets_array(Shots([1, 0, 0])).tolist() == [[0, -1]]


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


def assert_same_graph(rm, pm):
    assert (rm.num_nodes, rm.num_detectors, rm.num_fault_ids, rm.num_edges) == (
        pm.num_nodes, pm.num_detectors, pm.num_fault_ids, pm.num_edges)
    for (u, v, a), (x, y, b) in zip(rm.edges(), pm.edges()):
        # A merge that replaces an edge may leave its ends in either order.
        assert (u, v) == (x, y)
        assert a["fault_ids"] == b["fault_ids"]
        assert a["weight"] == pytest.approx(b["weight"], rel=1e-12)
        assert a["error_probability"] == pytest.approx(b["error_probability"], rel=1e-12)


def random_check_matrix(rng, rows, cols):
    h = np.zeros((rows, cols), dtype=np.uint8)
    for j in range(cols):
        h[rng.choice(rows, min(rows, int(rng.choice([0, 1, 2, 2, 2, 2]))), replace=False), j] = 1
    return h


def test_check_matrices_match_pymatching():
    from scipy.sparse import coo_matrix, csc_matrix, csr_matrix

    rng = np.random.default_rng(11)
    forms = [lambda h: h, lambda h: h.tolist(), lambda h: h.astype(bool), lambda h: h.astype(float),
             csc_matrix, csr_matrix, coo_matrix]
    unmatched = 0
    for case in range(300):
        rows, cols = int(rng.integers(1, 12)), int(rng.integers(1, 90))
        h = random_check_matrix(rng, rows, cols)
        kw = {}
        if rng.random() < 0.7:
            kw["weights"] = (float(rng.uniform(0.1, 5)) if rng.random() < 0.3
                             else rng.choice([rng.uniform(0.1, 5, cols),
                                              rng.uniform(-1, 5, cols),
                                              rng.integers(1, 6, cols).astype(float)]))
        if rng.random() < 0.4:
            kw["error_probabilities"] = rng.uniform(0.01, 0.4, cols) if rng.random() < 0.7 else 0.1
        reps = int(rng.choice([1, 1, 2, 4]))
        if rng.random() < 0.8:
            kw["repetitions"] = reps
            if rng.random() < 0.6:
                kw["timelike_weights"] = rng.uniform(0.1, 5, rows) if rng.random() < 0.6 else 2
                kw["measurement_error_probabilities"] = (
                    rng.uniform(0.01, 0.4, rows) if rng.random() < 0.6 else 0.2)
        else:
            reps = 1
        if rng.random() < 0.4:
            kw["faults_matrix"] = (rng.random((int(rng.integers(1, 80)), cols)) < 0.2).astype(int)
        if rng.random() < 0.5:
            kw["use_virtual_boundary_node"] = True
        if rng.random() < 0.5:
            kw["merge_strategy"] = str(rng.choice(["independent", "keep-original", "replace"]))
        form = forms[case % len(forms)]
        pm = pymatching.Matching.from_check_matrix(h, **kw)
        make = rust_matching.Matching if case % 2 else rust_matching.Matching.from_check_matrix
        rm = make(form(h), **kw)
        assert_same_graph(rm, pm)
        for _ in range(10):
            s = (rng.random((rows, reps)) < 0.3).astype(np.uint8)
            if reps == 1 and rng.random() < 0.5:
                s = s[:, 0]
            try:
                want, want_w = pm.decode(s, return_weight=True)
            except ValueError:
                unmatched += 1
                with pytest.raises(ValueError):
                    rm.decode(s)
                continue
            got, got_w = rm.decode(s, return_weight=True)
            np.testing.assert_array_equal(got, want)
            assert got_w == pytest.approx(want_w, rel=1e-12, abs=1e-12)
            np.testing.assert_array_equal(rm.decode_to_edges_array(s), pm.decode_to_edges_array(s))
            try:
                pairs = pm.decode_to_matched_dets_array(s)
            except ValueError:
                with pytest.raises(ValueError, match="negative weights"):
                    rm.decode_to_matched_dets_array(s)
                continue
            np.testing.assert_array_equal(rm.decode_to_matched_dets_array(s), pairs)
            assert rm.decode_to_matched_dets_dict(s) == pm.decode_to_matched_dets_dict(s)
    assert 0 < unmatched < 2000


def test_one_element_arrays_are_not_numbers():
    """Older NumPy (2.2) converts them to a number, which would then apply to every column."""
    h = np.array([[1, 1, 0], [0, 1, 1]])
    names = ("weights", "error_probabilities", "timelike_weights",
             "measurement_error_probabilities")
    for name in names:
        for x in (np.array([0.1]), np.array([[0.1]]), [0.1]):
            for make in (pymatching.Matching, rust_matching.Matching):
                with pytest.raises(ValueError):
                    make(h, repetitions=2, **{name: x})
        # With one column and one row, the length is right.
        one = {"repetitions": 2, name: np.array([0.1])}
        assert_same_graph(rust_matching.Matching([[1]], **one), pymatching.Matching([[1]], **one))
        # A number applies to all. NumPy's too, some of which PyMatching refuses.
        pm = pymatching.Matching(h, repetitions=2, **{name: 0.5})
        for x in (0.5, np.float64(0.5), np.float32(0.5), np.array(0.5)):
            assert_same_graph(rust_matching.Matching(h, repetitions=2, **{name: x}), pm)


def test_the_check_matrix_decoder_corrects_the_error():
    """Without PyMatching: the decoded columns reproduce the syndrome, with a weight no
    larger than the error's."""
    rng = np.random.default_rng(12)
    d = 40
    h = np.zeros((d - 1, d), dtype=int)  # repetition code
    h[np.arange(d - 1), np.arange(d - 1)] = h[np.arange(d - 1), np.arange(1, d)] = 1
    weights = rng.uniform(1, 2, d)
    m = rust_matching.Matching(h, weights=weights)
    for _ in range(200):
        error = (rng.random(d) < 0.2).astype(int)
        correction, w = m.decode(h @ error % 2, return_weight=True)
        np.testing.assert_array_equal(h @ correction % 2, h @ error % 2)
        assert w == pytest.approx(weights @ correction, rel=1e-6)
        assert w <= weights @ error + 1e-6


def test_check_matrix_input_is_left_alone_and_checked():
    from scipy.sparse import csc_matrix

    M = rust_matching.Matching
    h = csc_matrix(([1, 0, 1], [0, 1, 1], [0, 2, 3]), shape=(2, 2))  # an explicit zero
    m = M(h)
    assert h.nnz == 3 and m.num_edges == 2
    good = [[1, 1, 0], [0, 1, 1]]
    for bad, kw, match in [
        ([[2, 1], [0, 1]], {}, "element 2"),
        ([[-1, 1]], {}, "element -1"),
        ([[0.5, 1]], {}, "element 0.5"),
        ([[float("nan"), 1]], {}, "element nan"),
        (csc_matrix(([1, 1], [0, 0], [0, 2]), shape=(2, 1)), {}, "element 2"),  # twice the same
        ([[1], [1], [1]], {}, "column 0 has 3 ones"),
        (np.ones((2, 2, 2)), {}, "2D"),
        (good, {"weights": [1, 2]}, "length 2"),
        (good, {"weights": np.ones((3, 1))}, "1D"),
        (good, {"weights": float("nan")}, "NaN"),
        (good, {"error_probabilities": [0.1, 0.1, 2]}, "not between"),
        (good, {"error_probabilities": float("nan")}, "not between"),
        (good, {"faults_matrix": [[1, 0]]}, "2 columns"),
        (good, {"faults_matrix": [[1, 0, 3]]}, "element 3"),
        (good, {"merge_strategy": "magic"}, "magic"),
        (good, {"repetitions": 0}, "at least 1"),
        (good, {"repetitions": 2, "timelike_weights": [1, 2, 3]}, "length 3"),
        (good, {"repetitions": 2, "measurement_error_probabilities": [1]}, "length 1"),
        (good, {"repetitions": 2**62}, "largest supported"),
        (np.zeros((1, 200_000)), {"repetitions": 2**20}, "columns to add"),
    ]:
        with pytest.raises(ValueError, match=match):
            M(bad, **kw)
    assert M(np.zeros((0, 3)), repetitions=2**62).num_edges == 0
    assert M(np.zeros((3, 0))).num_detectors == 3


def test_the_constructor_takes_stim_objects():
    import networkx

    c = circuit("surface_code:rotated_memory_x", 3, 0.01)
    dem = c.detector_error_model(decompose_errors=True)
    dets, _ = sample(c, 300)
    M = rust_matching.Matching
    want = M.from_detector_error_model(dem, enable_correlations=True).decode_batch(
        dets, enable_correlations=True)
    for graph in [c, dem]:
        got = M(graph, enable_correlations=True).decode_batch(dets, enable_correlations=True)
        np.testing.assert_array_equal(got, want)
    assert M().num_nodes == 0
    with pytest.raises(TypeError, match="NetworkX"):
        M(networkx.Graph())


def test_syndromes_of_the_wrong_shape_are_refused():
    h = [[1, 1, 0], [0, 1, 1]]
    m = rust_matching.Matching(h, repetitions=3)  # 6 detectors and a boundary node
    pm = pymatching.Matching(h, repetitions=3)
    for shape in [(6,), (7,), (2, 3), (3, 2), (1, 6), (5,), (8,), (2, 2), (6, 2), (), (2, 3, 1)]:
        s = np.zeros(shape, dtype=np.uint8)
        try:
            pm.decode(s)
        except ValueError:
            for f in [m.decode, m.decode_to_edges_array, m.decode_to_matched_dets_array]:
                with pytest.raises(ValueError, match="shape"):
                    f(s)
        else:
            assert m.decode(s).tolist() == [0, 0, 0]


@pytest.mark.parametrize("correlated", [False, True])
def test_weights_past_64_observables_match_pymatching(correlated):
    c = circuit("surface_code:rotated_memory_x", 5, 0.01)
    text = str(c.detector_error_model(decompose_errors=True)) + "\nerror(0.001) D0 L90"
    dem = stim.DetectorErrorModel(text)
    kw = dict(enable_correlations=correlated)
    pm = pymatching.Matching.from_detector_error_model(dem, **kw)
    rm = rust_matching.Matching.from_detector_error_model(dem, **kw)
    dets, _ = sample(c, 1000)
    want, want_w = pm.decode_batch(dets, return_weights=True, **kw)
    got, got_w = rm.decode_batch(dets, return_weights=True, **kw)
    np.testing.assert_array_equal(got, want)
    assert_weights(got_w, want_w)
    assert rm.decode(dets[0], return_weight=True, **kw)[1] == got_w[0]


def test_a_low_reweighting_strength_restores_the_distance(tmp_path):
    """A distance 3 code corrects every single fault. Standard correlated matching does not
    (PyMatching issue 193, arXiv:2610.26785); the counts are those of PyMatching's PR 188."""
    dem = circuit("surface_code:rotated_memory_z", 3, 0.001).detector_error_model(
        decompose_errors=True).flattened()
    errors = [e.targets_copy() for e in dem if e.type == "error"]
    dets = np.zeros((len(errors), dem.num_detectors), dtype=np.uint8)
    obs = np.zeros((len(errors), dem.num_observables), dtype=np.uint8)
    for i, targets in enumerate(errors):
        for t in targets:
            if t.is_relative_detector_id():
                dets[i, t.val] ^= 1
            elif t.is_logical_observable_id():
                obs[i, t.val] ^= 1
    m = rust_matching.Matching.from_detector_error_model(dem, enable_correlations=True)
    packed = np.packbits(dets, axis=1, bitorder="little")
    dem_path, shots_path, out_path = tmp_path / "m.dem", tmp_path / "s.b8", tmp_path / "o.b8"
    dem.to_file(dem_path)
    packed.tofile(shots_path)
    assert (m.decode_batch(dets) == obs).all()
    for strength, wrong in [(1.0, 6), (0.5, 2), (0.2, 0), (0.1, 0), (0.05, 0)]:
        kw = dict(enable_correlations=True, reweighting_strength=strength)
        got = m.decode_batch(dets, **kw)
        assert (got != obs).any(axis=1).sum() == wrong
        np.testing.assert_array_equal([m.decode(s, **kw) for s in dets], got)
        decoder = rust_matching.sinter_decoders(strength)["rust_matching_correlated"]
        want = np.packbits(got, axis=1, bitorder="little")
        np.testing.assert_array_equal(
            decoder.compile_decoder_for_dem(dem=dem).decode_shots_bit_packed(
                bit_packed_detection_event_data=packed), want)
        decoder.decode_via_files(
            num_shots=len(dets), num_dets=dem.num_detectors, num_obs=dem.num_observables,
            dem_path=dem_path, dets_b8_in_path=shots_path,
            obs_predictions_b8_out_path=out_path, tmp_dir=tmp_path)
        np.testing.assert_array_equal(
            np.fromfile(out_path, dtype=np.uint8).reshape(want.shape), want)


def test_reweighting_strength_changes_weights_and_edges():
    # D2 D3 flips with probability 0.4 given D0 D1; the detour through D4 costs less than
    # its own probability, 0.2, and more than probability 0.4.
    m = rust_matching.Matching.from_detector_error_model("""
        error(0.14285714285714285) D0 D1
        error(0.14285714285714285) D2 D3
        error(0.08) D0 D1 ^ D2 D3
        error(0.45) D2 D4
        error(0.3) D3 D4""", enable_correlations=True)
    shot = np.array([1, 1, 1, 1, 0], dtype=np.uint8)
    direct, detour = [[0, 1], [2, 3]], [[0, 1], [2, 4], [3, 4]]
    for strength, edges in [(1.0, direct), (0.5, detour), (1.0, direct)]:
        got = m.decode_to_edges_array(shot, enable_correlations=True,
                                      reweighting_strength=strength)
        assert sorted(sorted(e) for e in got.tolist()) == edges
    # Weights: the default is 1, and plain decoding ignores the strength.
    kw = dict(return_weight=True, enable_correlations=True)
    assert m.decode(shot, **kw)[1] == m.decode(shot, reweighting_strength=1.0, **kw)[1]
    assert m.decode(shot, **kw)[1] < m.decode(shot, reweighting_strength=0.5, **kw)[1]
    m.decode(shot, reweighting_strength=0.0)
    for bad in (0.0, -1.0, float("nan"), float("inf")):
        for f in (m.decode, m.decode_to_edges_array):
            with pytest.raises(ValueError, match="positive"):
                f(shot, enable_correlations=True, reweighting_strength=bad)
        with pytest.raises(ValueError, match="positive"):
            m.decode_batch(shot[None], enable_correlations=True, reweighting_strength=bad)


def reweighted_by_hand(dem, first_pass, strength):
    """The weights of the second pass, from the model alone: an edge correlated with one of
    the first pass has probability min(0.5, strength * P(both) / P(the first))."""
    marginal, joint = {}, {}
    for e in dem.flattened():
        if e.type != "error":
            continue
        p = e.args_copy()[0]
        parts = [tuple(sorted(t.val for t in part if t.is_relative_detector_id()))
                 for part in e.target_groups()]
        for a in parts:
            q = marginal.get(a, 0.0)
            marginal[a] = p * (1 - q) + q * (1 - p)
            for b in parts:
                if a != b:
                    q = joint.get((a, b), 0.0)
                    joint[a, b] = p * (1 - q) + q * (1 - p)
    weights = {a: np.log((1 - p) / p) for a, p in marginal.items()}
    for (a, b), p in joint.items():
        if a in first_pass:
            q = min(0.5, strength * p / marginal[a])
            weights[b] = min(weights[b], np.log((1 - q) / q))
    return weights


@pytest.mark.parametrize("strength", [1.0, 0.3])
def test_correlated_matched_dets(strength):
    """PyMatching 2.4 has no correlated matched pairs (its issue 161): compared with its
    plain ones on a graph reweighted by hand."""
    c = circuit("surface_code:rotated_memory_x", 5, 0.02)
    rng = np.random.default_rng(3)
    dem = stim.DetectorErrorModel()  # random probabilities, so that no two matchings tie
    for e in c.detector_error_model(decompose_errors=True).flattened():
        if e.type == "error":
            dem.append("error", e.args_copy()[0] * rng.uniform(0.5, 1.5), e.targets_copy())
    dets, _ = sample(c, 150)
    pm = pymatching.Matching.from_detector_error_model(dem)
    rm = rust_matching.Matching.from_detector_error_model(dem, enable_correlations=True)
    kw = dict(enable_correlations=True, reweighting_strength=strength)
    changed = 0
    for s in dets:
        first = {tuple(sorted(x for x in e if x >= 0))
                 for e in pm.decode_to_edges_array(s).tolist()}
        by_hand = pymatching.Matching()
        for nodes, w in reweighted_by_hand(dem, first, strength).items():
            if len(nodes) == 1:
                by_hand.add_boundary_edge(nodes[0], weight=w)
            else:
                by_hand.add_edge(*nodes, weight=w)
        padded = s[:by_hand.num_detectors]
        want = {frozenset(p) for p in by_hand.decode_to_matched_dets_array(padded).tolist()}
        got = rm.decode_to_matched_dets_array(s, **kw)
        assert {frozenset(p) for p in got.tolist()} == want
        as_dict = rm.decode_to_matched_dets_dict(s, **kw)
        assert {frozenset((u, -1 if v is None else v)) for u, v in as_dict.items()} == want
        np.testing.assert_array_equal(rm.decode_to_matched_dets_array(s),
                                      pm.decode_to_matched_dets_array(s))
        changed += want != {frozenset(p) for p in pm.decode_to_matched_dets_array(s).tolist()}
    assert changed > 10
    with pytest.raises(ValueError, match="positive"):
        rm.decode_to_matched_dets_array(dets[0], enable_correlations=True,
                                        reweighting_strength=0)


@pytest.mark.parametrize("correlated", [False, True])
def test_stim_circuits_match_pymatching(tmp_path, correlated):
    c = circuit("surface_code:rotated_memory_x", 5, 0.01)
    path = tmp_path / "c.stim"
    c.to_file(path)
    dets, _ = sample(c, 1000)
    kw = dict(enable_correlations=correlated)
    want = pymatching.Matching.from_stim_circuit(c, **kw).decode_batch(dets, **kw)
    for m in (rust_matching.Matching.from_stim_circuit(c, **kw),
              rust_matching.Matching.from_stim_circuit_file(path, **kw),
              rust_matching.Matching.from_stim_circuit_file(str(path), **kw)):
        np.testing.assert_array_equal(m.decode_batch(dets, **kw), want)
    with pytest.raises(TypeError, match="stim.Circuit"):
        rust_matching.Matching.from_stim_circuit("H 0")
    with pytest.raises((ValueError, OSError)):
        rust_matching.Matching.from_stim_circuit_file(tmp_path / "missing.stim")


def decode_in_worker(args):
    m, shots, kw = args
    return m.decode_batch(shots, return_weights=True, **kw)


@pytest.mark.parametrize("correlated", [False, True])
def test_pickle_and_copy(correlated):
    c = circuit("surface_code:rotated_memory_x", 5, 0.01)
    kw = dict(enable_correlations=correlated)
    m = rust_matching.Matching.from_stim_circuit(c, **kw)
    dets, _ = sample(c, 1000)
    want = m.decode_batch(dets, return_weights=True, **kw)
    copies = [pickle.loads(pickle.dumps(m, protocol=p)) for p in range(2, 6)]
    copies += [copy.copy(m), copy.deepcopy(m)]
    for other in copies:
        assert (other.edges(), repr(other)) == (m.edges(), repr(m))
        for a, b in zip(other.decode_batch(dets, return_weights=True, **kw), want):
            np.testing.assert_array_equal(a, b)
    # A copy is its own graph.
    copies[-1].add_boundary_edge(0, weight=0.0, merge_strategy="replace")
    assert copies[-1].edges() != m.edges()
    # Sent to other processes, the usual reason to pickle.
    with multiprocessing.get_context("spawn").Pool(2) as pool:
        parts = pool.map(decode_in_worker, [(m, dets[:500], kw), (m, dets[500:], kw)])
    for a, b in zip(map(np.concatenate, zip(*parts)), want):
        np.testing.assert_array_equal(a, b)
    with pytest.raises(ValueError, match="to_bytes"):
        rust_matching.Matching().__setstate__(b"not a graph")


def test_models_with_weights_rounded_below_zero_load():
    """PyMatching issue 196: refused or not, depending on the order of the errors."""
    lines = ["error(0.1) D0 D1 L0", "error(0.01) D0 D1 L0 ^ D2 D3",
             "error(0.499999999999) D2 D3", "error(0.499999999999) D2 D3"]
    filed, reordered = "\n".join(lines), "\n".join(lines[2:] + lines[:2])
    kw = dict(enable_correlations=True)
    pm = pymatching.Matching.from_detector_error_model(stim.DetectorErrorModel(reordered), **kw)
    for text in (filed, reordered):
        rm = rust_matching.Matching.from_detector_error_model(text, **kw)
        for shot in ([0, 0, 0, 0], [1, 1, 0, 0], [0, 0, 1, 1], [1, 1, 1, 1]):
            np.testing.assert_array_equal(rm.decode(shot, **kw), pm.decode(shot, **kw))
