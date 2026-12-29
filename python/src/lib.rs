//! Python bindings of rust_matching: `import rust_matching`.
//!
//! `Matching` follows PyMatching's `Matching` (the same names, arguments and NumPy
//! arrays), so code written for PyMatching ports by changing the import. Decoding runs
//! without the GIL.

use numpy::ndarray::Array2;
use numpy::{
    IntoPyArray, PyArray2, PyArrayDescrMethods, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArray,
    PyUntypedArrayMethods,
};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::IntoPyDict;
use rust_matching::{
    Dem, MAX_BATCH_OUTPUT, MAX_LOAD_STEPS, MAX_NODE_INDEX, MAX_PACKED_OBSERVABLES, MergeStrategy,
};

fn err(e: impl ToString) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn merge_strategy(name: &str) -> PyResult<MergeStrategy> {
    Ok(match name {
        "disallow" => MergeStrategy::Disallow,
        "independent" => MergeStrategy::Independent,
        "smallest-weight" => MergeStrategy::SmallestWeight,
        "keep-original" => MergeStrategy::KeepOriginal,
        "replace" => MergeStrategy::Replace,
        other => {
            return Err(err(format!(
                "unknown merge_strategy '{other}' (disallow, independent, smallest-weight, \
                 keep-original, replace)"
            )));
        }
    })
}

/// `fault_ids` as PyMatching takes them: None, an int, or an iterable of ints.
fn fault_ids(ids: Option<&Bound<'_, PyAny>>) -> PyResult<Vec<usize>> {
    match ids {
        None => Ok(Vec::new()),
        Some(x) if x.is_none() => Ok(Vec::new()),
        Some(x) => match x.extract::<usize>() {
            Ok(k) => Ok(vec![k]),
            Err(_) => x.try_iter()?.map(|k| k?.extract::<usize>()).collect(),
        },
    }
}

/// An array of bool or numbers as uint8, not zero where the entry is not zero (a cast would
/// turn 256 into 0). Arrays of bool and uint8 are not copied.
fn as_u8<'py>(x: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    let py = x.py();
    let arr = PyModule::import(py, "numpy")?
        .call_method1("asarray", (x,))?
        .cast_into::<PyUntypedArray>()?;
    let (u8_type, bool_type) = (numpy::dtype::<u8>(py), numpy::dtype::<bool>(py));
    if arr.dtype().is_equiv_to(&u8_type) {
        Ok(arr.into_any())
    } else if arr.dtype().is_equiv_to(&bool_type) {
        arr.call_method1("view", (u8_type,))
    } else {
        arr.call_method1("__ne__", (0,))?
            .call_method1("view", (u8_type,))
    }
}

/// Shots with an entry per detector, packed to a bit per detector.
fn pack_bits<'py>(shots: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    let kwargs = [("bitorder", "little")].into_py_dict(shots.py())?;
    PyModule::import(shots.py(), "numpy")?.call_method(
        "packbits",
        (as_u8(shots)?, 1),
        Some(&kwargs),
    )
}

fn events_of(row: impl Iterator<Item = u8>) -> Vec<usize> {
    row.enumerate()
        .filter(|&(_, v)| v != 0)
        .map(|(i, _)| i)
        .collect()
}

/// The positions of the bits that are 1, among the first `bits`.
fn ones(packed: &[u8], bits: usize, out: &mut Vec<usize>) {
    out.clear();
    for (i, &byte) in packed.iter().enumerate() {
        let mut b = byte;
        while b != 0 {
            let k = i * 8 + b.trailing_zeros() as usize;
            if k < bits {
                out.push(k);
            }
            b &= b - 1;
        }
    }
}

/// Minimum-weight perfect matching: PyMatching 2's sparse blossom, the same predictions.
#[pyclass(module = "rust_matching")]
struct Matching {
    inner: rust_matching::Matching,
}

impl Matching {
    fn dense_width(&self) -> PyResult<usize> {
        let n = self.inner.num_observables();
        if n > MAX_PACKED_OBSERVABLES {
            return Err(err(format!(
                "observable {} is too large for a dense prediction array",
                n - 1
            )));
        }
        Ok(n)
    }

    /// Detection events of one syndrome, in the shapes PyMatching takes: an entry per
    /// detector (boundary nodes may follow), or a (checks, repetitions) array.
    fn syndrome_events(&self, syndrome: &Bound<'_, PyAny>) -> PyResult<Vec<usize>> {
        let arr = as_u8(syndrome)?;
        let (detectors, nodes) = (self.inner.num_detectors(), self.inner.num_nodes());
        if let Ok(row) = arr.extract::<PyReadonlyArray1<'_, u8>>() {
            let row = row.as_array();
            if (detectors..=nodes).contains(&row.len()) {
                return Ok(events_of(row.iter().copied()));
            }
        } else if let Ok(rows) = arr.extract::<PyReadonlyArray2<'_, u8>>() {
            let rows = rows.as_array();
            if rows.len() == detectors {
                // Repetition after repetition.
                return Ok(events_of(rows.t().iter().copied()));
            }
        }
        Err(err(format!(
            "The shape {} of the syndrome is not valid for {detectors} detectors.",
            arr.getattr("shape")?.str()?
        )))
    }

    fn matched_pairs(
        &mut self,
        py: Python<'_>,
        syndrome: &Bound<'_, PyAny>,
        correlated: bool,
        strength: f64,
    ) -> PyResult<Vec<(usize, Option<usize>)>> {
        self.set_strength(correlated, strength)?;
        let events = self.syndrome_events(syndrome)?;
        py.detach(|| {
            if correlated {
                self.inner.decode_to_matched_pairs_correlated(&events)
            } else {
                self.inner.decode_to_matched_pairs(&events)
            }
        })
        .map_err(err)
    }

    /// Correlated decoding only, as in PyMatching: other calls ignore the strength.
    fn set_strength(&mut self, correlated: bool, strength: f64) -> PyResult<()> {
        if correlated {
            self.inner.set_reweighting_strength(strength).map_err(err)?;
        }
        Ok(())
    }

    /// One shot: predicted observables as indices, and the weight.
    fn decode_events(
        &mut self,
        events: &[usize],
        correlated: bool,
    ) -> Result<(Vec<usize>, f64), rust_matching::Error> {
        let m = &mut self.inner;
        if m.num_observables() <= 64 {
            let (mask, w) = if correlated {
                m.decode_correlated_with_weight(events)?
            } else {
                m.decode_with_weight(events)?
            };
            let mut obs = Vec::new();
            ones(&mask.to_le_bytes(), 64, &mut obs);
            return Ok((obs, w));
        }
        if correlated {
            m.decode_to_observables_correlated_with_weight(events)
        } else {
            m.decode_to_observables_with_weight(events)
        }
    }
}

#[pymethods]
impl Matching {
    /// An empty graph, to fill with `add_edge` and `add_boundary_edge`; or, from `graph`, a
    /// check matrix (see `from_check_matrix`), a `stim.DetectorErrorModel` or a
    /// `stim.Circuit`.
    #[new]
    #[pyo3(signature = (graph = None, weights = None, error_probabilities = None,
        repetitions = None, timelike_weights = None, measurement_error_probabilities = None, *,
        enable_correlations = false, faults_matrix = None, merge_strategy = "smallest-weight",
        use_virtual_boundary_node = false))]
    #[allow(clippy::too_many_arguments)] // PyMatching's signature
    fn new(
        py: Python<'_>,
        graph: Option<&Bound<'_, PyAny>>,
        weights: Option<&Bound<'_, PyAny>>,
        error_probabilities: Option<&Bound<'_, PyAny>>,
        repetitions: Option<usize>,
        timelike_weights: Option<&Bound<'_, PyAny>>,
        measurement_error_probabilities: Option<&Bound<'_, PyAny>>,
        enable_correlations: bool,
        faults_matrix: Option<&Bound<'_, PyAny>>,
        merge_strategy: &str,
        use_virtual_boundary_node: bool,
    ) -> PyResult<Matching> {
        let Some(graph) = graph else {
            return Ok(Matching {
                inner: rust_matching::Matching::new(),
            });
        };
        if graph.hasattr("detector_error_model")? {
            return Matching::from_stim_circuit(py, graph, enable_correlations);
        }
        if graph.get_type().name()? == "DetectorErrorModel" {
            return Matching::from_detector_error_model(py, graph, enable_correlations);
        }
        if graph.hasattr("nodes")? {
            return Err(PyTypeError::new_err(
                "NetworkX and rustworkx graphs are not supported: add their edges with add_edge",
            ));
        }
        Matching::from_check_matrix(
            graph,
            weights,
            error_probabilities,
            repetitions,
            timelike_weights,
            measurement_error_probabilities,
            faults_matrix,
            merge_strategy,
            use_virtual_boundary_node,
        )
    }

    /// The graph of a binary check matrix (NumPy array, nested lists or SciPy sparse), as
    /// PyMatching's `Matching.from_check_matrix`: a node per row and an edge per column,
    /// which must hold one or two ones. Column j flips the fault ids i with
    /// `faults_matrix[i, j] == 1`, by default j alone.
    ///
    /// `weights` and `error_probabilities` are a number or one per column. With
    /// `repetitions` > 1 the graph is repeated in time, each check linked to its next
    /// repetition by an edge with `timelike_weights` and `measurement_error_probabilities`
    /// (a number, or one per row). A column with a single one is an edge to an extra
    /// boundary node, or to no node with `use_virtual_boundary_node=True`.
    #[staticmethod]
    #[pyo3(signature = (check_matrix, weights = None, error_probabilities = None,
        repetitions = None, timelike_weights = None, measurement_error_probabilities = None, *,
        faults_matrix = None, merge_strategy = "smallest-weight",
        use_virtual_boundary_node = false))]
    #[allow(clippy::too_many_arguments)]
    fn from_check_matrix(
        check_matrix: &Bound<'_, PyAny>,
        weights: Option<&Bound<'_, PyAny>>,
        error_probabilities: Option<&Bound<'_, PyAny>>,
        repetitions: Option<usize>,
        timelike_weights: Option<&Bound<'_, PyAny>>,
        measurement_error_probabilities: Option<&Bound<'_, PyAny>>,
        faults_matrix: Option<&Bound<'_, PyAny>>,
        merge_strategy: &str,
        use_virtual_boundary_node: bool,
    ) -> PyResult<Matching> {
        let merge = self::merge_strategy(merge_strategy)?;
        let (rows, columns) = matrix_columns(check_matrix, "check_matrix")?;
        let n = columns.len();
        let (num_faults, faults) = match faults_matrix {
            Some(f) => matrix_columns(f, "faults_matrix")?,
            None => (n, (0..n).map(|j| vec![j]).collect()),
        };
        if faults.len() != n {
            return Err(err(format!(
                "faults_matrix has {} columns but check_matrix has {n}",
                faults.len()
            )));
        }
        let weights = per_item(weights, 1.0, n, "weights", "column")?;
        let probabilities = per_item(
            error_probabilities,
            -1.0,
            n,
            "error_probabilities",
            "column",
        )?;
        let repetitions = repetitions.unwrap_or(1);
        if repetitions == 0 {
            return Err(err("repetitions must be at least 1"));
        }
        // Without checks there is nothing to repeat.
        let repetitions = if rows == 0 { 1 } else { repetitions };
        let detectors = rows
            .checked_mul(repetitions)
            .filter(|&d| d <= MAX_NODE_INDEX)
            .ok_or_else(|| {
                err(format!(
                    "{rows} checks repeated {repetitions} times: the largest supported node \
                     index is {MAX_NODE_INDEX}"
                ))
            })?;
        if (n as u128) * (repetitions as u128) > MAX_LOAD_STEPS as u128 {
            return Err(err(format!("more than {MAX_LOAD_STEPS} columns to add")));
        }
        let known = |p: f64| (p >= 0.0 || p.is_nan()).then_some(p); // -1: not given
        let mut m = rust_matching::Matching::new();
        m.ensure_num_nodes(detectors).map_err(err)?;
        m.ensure_num_observables(num_faults);
        let mut has_boundary = false;
        for start in (0..repetitions).map(|r| r * rows) {
            for (j, column) in columns.iter().enumerate() {
                let (w, p) = (weights[j], known(probabilities[j]));
                match column[..] {
                    [] => Ok(()),
                    [u] if use_virtual_boundary_node => {
                        m.add_boundary_edge(start + u, &faults[j], w, p, merge)
                    }
                    [u] => {
                        has_boundary = true;
                        m.add_edge(start + u, detectors, &faults[j], w, p, merge)
                    }
                    [u, v] => m.add_edge(start + u, start + v, &faults[j], w, p, merge),
                    _ => {
                        return Err(err(format!(
                            "`check_matrix` must contain at most two ones per column, but \
                             column {j} has {} ones.",
                            column.len()
                        )));
                    }
                }
                .map_err(err)?;
            }
        }
        if repetitions > 1 {
            let weights = per_item(timelike_weights, 1.0, rows, "timelike_weights", "row")?;
            let probabilities = per_item(
                measurement_error_probabilities,
                -1.0,
                rows,
                "measurement_error_probabilities",
                "row",
            )?;
            for u in 0..detectors - rows {
                let (w, p) = (weights[u % rows], known(probabilities[u % rows]));
                m.add_edge(u, u + rows, &[], w, p, merge).map_err(err)?;
            }
        }
        if has_boundary {
            m.set_boundary_nodes(&[detectors]);
        }
        Ok(Matching { inner: m })
    }

    /// The graph of a detector error model (a `stim.DetectorErrorModel` or its text), as
    /// PyMatching's `Matching.from_detector_error_model`. Correlated matching needs
    /// errors decomposed into graphlike parts (`decompose_errors=True`).
    #[staticmethod]
    #[pyo3(signature = (model, *, enable_correlations = false))]
    fn from_detector_error_model(
        py: Python<'_>,
        model: &Bound<'_, PyAny>,
        enable_correlations: bool,
    ) -> PyResult<Matching> {
        let text: String = match model.extract::<String>() {
            Ok(s) => s,
            Err(_) => model.str()?.to_string(),
        };
        py.detach(|| load(&text, enable_correlations))
    }

    /// `from_detector_error_model` for a `.dem` file.
    #[staticmethod]
    #[pyo3(signature = (path, *, enable_correlations = false))]
    fn from_detector_error_model_file(
        py: Python<'_>,
        path: std::path::PathBuf,
        enable_correlations: bool,
    ) -> PyResult<Matching> {
        let text =
            std::fs::read_to_string(&path).map_err(|e| err(format!("{}: {e}", path.display())))?;
        py.detach(|| load(&text, enable_correlations))
    }

    /// The graph of a `stim.Circuit`'s detector error model, with its errors decomposed.
    #[staticmethod]
    #[pyo3(signature = (circuit, *, enable_correlations = false))]
    fn from_stim_circuit(
        py: Python<'_>,
        circuit: &Bound<'_, PyAny>,
        enable_correlations: bool,
    ) -> PyResult<Matching> {
        if !circuit.hasattr("detector_error_model")? {
            return Err(PyTypeError::new_err(format!(
                "`circuit` must be a `stim.Circuit`, not {}",
                circuit.get_type()
            )));
        }
        let kw = pyo3::types::PyDict::new(py);
        kw.set_item("decompose_errors", true)?;
        let dem = circuit.call_method("detector_error_model", (), Some(&kw))?;
        Matching::from_detector_error_model(py, &dem, enable_correlations)
    }

    /// `from_stim_circuit` for a `.stim` file. Needs stim.
    #[staticmethod]
    #[pyo3(signature = (path, *, enable_correlations = false))]
    fn from_stim_circuit_file(
        py: Python<'_>,
        path: std::path::PathBuf,
        enable_correlations: bool,
    ) -> PyResult<Matching> {
        let stim = py.import("stim")?;
        let circuit = stim
            .getattr("Circuit")?
            .call_method1("from_file", (path,))?;
        Matching::from_stim_circuit(py, &circuit, enable_correlations)
    }

    /// Pickling, and with it `copy.deepcopy` and sending a graph to another process.
    fn __getstate__<'py>(&self, py: Python<'py>) -> Bound<'py, pyo3::types::PyBytes> {
        pyo3::types::PyBytes::new(py, &self.inner.to_bytes())
    }

    fn __setstate__(&mut self, state: &[u8]) -> PyResult<()> {
        self.inner = rust_matching::Matching::from_bytes(state).map_err(err)?;
        Ok(())
    }

    /// Adds the edge (node1, node2), flipping the observables `fault_ids`.
    #[pyo3(signature = (node1, node2, fault_ids = None, weight = 1.0, error_probability = None,
        *, merge_strategy = "disallow"))]
    fn add_edge(
        &mut self,
        node1: usize,
        node2: usize,
        fault_ids: Option<&Bound<'_, PyAny>>,
        weight: f64,
        error_probability: Option<f64>,
        merge_strategy: &str,
    ) -> PyResult<()> {
        let ids = self::fault_ids(fault_ids)?;
        let p = error_probability.filter(|&p| p >= 0.0);
        let s = self::merge_strategy(merge_strategy)?;
        self.inner
            .add_edge(node1, node2, &ids, weight, p, s)
            .map_err(err)
    }

    /// Adds an edge from `node` to the boundary.
    #[pyo3(signature = (node, fault_ids = None, weight = 1.0, error_probability = None,
        *, merge_strategy = "disallow"))]
    fn add_boundary_edge(
        &mut self,
        node: usize,
        fault_ids: Option<&Bound<'_, PyAny>>,
        weight: f64,
        error_probability: Option<f64>,
        merge_strategy: &str,
    ) -> PyResult<()> {
        let ids = self::fault_ids(fault_ids)?;
        let p = error_probability.filter(|&p| p >= 0.0);
        let s = self::merge_strategy(merge_strategy)?;
        self.inner
            .add_boundary_edge(node, &ids, weight, p, s)
            .map_err(err)
    }

    /// Marks nodes as boundary nodes.
    fn set_boundary_nodes(&mut self, nodes: &Bound<'_, PyAny>) -> PyResult<()> {
        let nodes: Vec<usize> = nodes
            .try_iter()?
            .map(|n| n?.extract::<usize>())
            .collect::<PyResult<_>>()?;
        self.inner.set_boundary_nodes(&nodes);
        Ok(())
    }

    /// Nodes that are not boundary nodes.
    #[getter]
    fn num_detectors(&self) -> usize {
        self.inner.num_detectors()
    }
    /// Nodes, boundary nodes included.
    #[getter]
    fn num_nodes(&self) -> usize {
        self.inner.num_nodes()
    }
    /// Observables: one past the largest used.
    #[getter]
    fn num_fault_ids(&self) -> usize {
        self.inner.num_observables()
    }
    /// Edges, boundary edges included.
    #[getter]
    fn num_edges(&self) -> usize {
        self.inner.num_edges()
    }

    fn __repr__(&self) -> String {
        format!(
            "<rust_matching.Matching object with {} detectors, {} boundary nodes, and {} edges>",
            self.inner.num_detectors(),
            self.inner.num_nodes() - self.inner.num_detectors(),
            self.inner.num_edges()
        )
    }

    /// Decodes one shot (a 1D array, one entry per detector, nonzero = fired): the
    /// predicted observable flips as a uint8 array of length `num_fault_ids`, and the
    /// solution weight with `return_weight=True`. With `enable_correlations=True`, a
    /// `reweighting_strength` below 1 lowers the weights of correlated edges less, which is
    /// safer at low error rates (arXiv:2610.26785); 1 is PyMatching 2.4's rule.
    #[pyo3(signature = (syndrome, *, return_weight = false, enable_correlations = false,
        reweighting_strength = 1.0))]
    fn decode<'py>(
        &mut self,
        py: Python<'py>,
        syndrome: &Bound<'py, PyAny>,
        return_weight: bool,
        enable_correlations: bool,
        reweighting_strength: f64,
    ) -> PyResult<Bound<'py, PyAny>> {
        self.set_strength(enable_correlations, reweighting_strength)?;
        let width = self.dense_width()?;
        let events = self.syndrome_events(syndrome)?;
        let (obs, w) = py
            .detach(|| self.decode_events(&events, enable_correlations))
            .map_err(err)?;
        let mut bits = vec![0u8; width];
        obs.iter().for_each(|&k| bits[k] = 1);
        let pred = bits.into_pyarray(py).into_any();
        if return_weight {
            Ok((pred, w).into_pyobject(py)?.into_any())
        } else {
            Ok(pred)
        }
    }

    /// Decodes many shots: a (shots, detectors) array, or (shots, ceil(detectors / 8))
    /// bytes packed as Stim packs them with `bit_packed_shots=True`. Returns a (shots,
    /// num_fault_ids) uint8 array, packed into (shots, ceil(num_fault_ids / 8)) bytes
    /// with `bit_packed_predictions=True`; and the weights with `return_weights=True`.
    #[pyo3(signature = (shots, *, return_weights = false, bit_packed_shots = false,
        bit_packed_predictions = false, enable_correlations = false, reweighting_strength = 1.0))]
    #[allow(clippy::too_many_arguments)] // PyMatching's signature
    fn decode_batch<'py>(
        &mut self,
        py: Python<'py>,
        shots: &Bound<'py, PyAny>,
        return_weights: bool,
        bit_packed_shots: bool,
        bit_packed_predictions: bool,
        enable_correlations: bool,
        reweighting_strength: f64,
    ) -> PyResult<Bound<'py, PyAny>> {
        self.set_strength(enable_correlations, reweighting_strength)?;
        let width = self.dense_width()?;
        let shots = py.import("numpy")?.call_method1("asarray", (shots,))?;
        let (num_shots, cols): (usize, usize) = shots
            .getattr("shape")?
            .extract()
            .map_err(|_| err("expected a 2D array of shots"))?;
        let nodes = self.inner.num_nodes();
        let (arr, bits) = if !bit_packed_shots {
            (pack_bits(&shots)?, cols)
        } else if cols == nodes.div_ceil(8) {
            // Bits past the graph's nodes in a shot's last byte are padding.
            (as_u8(&shots)?, nodes)
        } else {
            (as_u8(&shots)?, cols * 8)
        };
        let rows: PyReadonlyArray2<'_, u8> = arr.extract()?;
        let data = rows.as_array();
        let data = data.as_standard_layout();
        let data = data.as_slice().unwrap();
        let packed_width = width.div_ceil(8);
        let out_width = if bit_packed_predictions {
            packed_width
        } else {
            width
        };
        if num_shots
            .checked_mul(out_width)
            .is_none_or(|n| n > MAX_BATCH_OUTPUT.max(num_shots * cols))
        {
            return Err(err(format!(
                "the predictions of {num_shots} shots, {out_width} bytes each, take too much \
                 memory: decode them in smaller batches"
            )));
        }
        let mut weights = Vec::new();
        let packed: Vec<u8> = if !return_weights && !data.is_empty() {
            py.detach(|| {
                if enable_correlations {
                    self.inner.decode_batch_correlated(data, bits)
                } else {
                    self.inner.decode_batch(data, bits)
                }
            })
            .map_err(err)?
        } else {
            let mut out = vec![0u8; num_shots * packed_width];
            let stride = bits.div_ceil(8);
            let mut events = Vec::new();
            py.detach(|| -> Result<(), rust_matching::Error> {
                for s in 0..num_shots {
                    ones(&data[s * stride..(s + 1) * stride], bits, &mut events);
                    let (obs, w) = self.decode_events(&events, enable_correlations)?;
                    for k in obs {
                        out[s * packed_width + k / 8] |= 1 << (k % 8);
                    }
                    if return_weights {
                        weights.push(w);
                    }
                }
                Ok(())
            })
            .map_err(err)?;
            out
        };
        let predictions = if bit_packed_predictions {
            Array2::from_shape_vec((num_shots, packed_width), packed)
                .unwrap()
                .into_pyarray(py)
        } else {
            Array2::from_shape_fn((num_shots, width), |(s, k)| {
                packed[s * packed_width + k / 8] >> (k % 8) & 1
            })
            .into_pyarray(py)
        };
        if return_weights {
            Ok((predictions, weights.into_pyarray(py))
                .into_pyobject(py)?
                .into_any())
        } else {
            Ok(predictions.into_any())
        }
    }

    /// The edges of a minimum-weight solution as a (k, 2) int64 array, -1 for the
    /// boundary, in PyMatching's order.
    #[pyo3(signature = (syndrome, *, enable_correlations = false, reweighting_strength = 1.0))]
    fn decode_to_edges_array<'py>(
        &mut self,
        py: Python<'py>,
        syndrome: &Bound<'py, PyAny>,
        enable_correlations: bool,
        reweighting_strength: f64,
    ) -> PyResult<Bound<'py, PyArray2<i64>>> {
        self.set_strength(enable_correlations, reweighting_strength)?;
        let events = self.syndrome_events(syndrome)?;
        let edges = py
            .detach(|| {
                if enable_correlations {
                    self.inner.decode_to_edges_correlated(&events)
                } else {
                    self.inner.decode_to_edges(&events)
                }
            })
            .map_err(err)?;
        Ok(pairs_array(&edges).into_pyarray(py))
    }

    /// The detection events matched to each other, as a (k, 2) int64 array, -1 for the
    /// boundary, in PyMatching's order. Not for graphs with negative weights.
    #[pyo3(signature = (syndrome, *, enable_correlations = false, reweighting_strength = 1.0))]
    fn decode_to_matched_dets_array<'py>(
        &mut self,
        py: Python<'py>,
        syndrome: &Bound<'py, PyAny>,
        enable_correlations: bool,
        reweighting_strength: f64,
    ) -> PyResult<Bound<'py, PyArray2<i64>>> {
        let pairs = self.matched_pairs(py, syndrome, enable_correlations, reweighting_strength)?;
        Ok(pairs_array(&pairs).into_pyarray(py))
    }

    /// The same matching as a dict from each detection event to the one it is matched to,
    /// or to None for the boundary.
    #[pyo3(signature = (syndrome, *, enable_correlations = false, reweighting_strength = 1.0))]
    fn decode_to_matched_dets_dict(
        &mut self,
        py: Python<'_>,
        syndrome: &Bound<'_, PyAny>,
        enable_correlations: bool,
        reweighting_strength: f64,
    ) -> PyResult<std::collections::BTreeMap<usize, Option<usize>>> {
        let pairs = self.matched_pairs(py, syndrome, enable_correlations, reweighting_strength)?;
        Ok(pairs
            .into_iter()
            .flat_map(|(u, v)| [Some((u, v)), v.map(|v| (v, Some(u)))])
            .flatten()
            .collect())
    }

    /// The edges as (node1, node2 or None, data) tuples, data a dict with the weight,
    /// error probability (-1 if unknown) and fault ids, as PyMatching's `edges()`.
    fn edges<'py>(&self, py: Python<'py>) -> PyResult<Vec<Bound<'py, PyAny>>> {
        self.inner
            .edges()
            .map(|(u, v, e)| {
                let data = pyo3::types::PyDict::new(py);
                data.set_item(
                    "fault_ids",
                    e.observables
                        .iter()
                        .copied()
                        .collect::<std::collections::BTreeSet<_>>(),
                )?;
                data.set_item("weight", e.weight)?;
                data.set_item("error_probability", e.probability.unwrap_or(-1.0))?;
                Ok((u, v, data).into_pyobject(py)?.into_any())
            })
            .collect()
    }
}

/// Pairs of nodes as a (k, 2) array, -1 for the boundary.
fn pairs_array(pairs: &[(usize, Option<usize>)]) -> Array2<i64> {
    Array2::from_shape_fn((pairs.len(), 2), |(i, j)| match (j, pairs[i]) {
        (0, (u, _)) => u as i64,
        (_, (_, v)) => v.map_or(-1, |v| v as i64),
    })
}

/// A binary matrix (dense, or SciPy sparse) as its number of rows and, for each column,
/// the rows of its ones, ascending.
fn matrix_columns(x: &Bound<'_, PyAny>, name: &str) -> PyResult<(usize, Vec<Vec<usize>>)> {
    let np = x.py().import("numpy")?;
    let (shape, rows, cols, data) = if x.hasattr("tocsc")? {
        // A copy: PyMatching drops the zeros of the caller's matrix.
        let m = x.call_method0("tocsc")?.call_method0("copy")?;
        m.call_method0("sum_duplicates")?;
        m.call_method0("eliminate_zeros")?;
        let m = m.call_method0("tocoo")?;
        (
            m.getattr("shape")?,
            m.getattr("row")?,
            m.getattr("col")?,
            m.getattr("data")?,
        )
    } else {
        let m = np.call_method1("atleast_2d", (x,))?.getattr("T")?;
        let ones = m.call_method0("nonzero")?;
        if ones.len()? != 2 {
            return Err(err(format!("`{name}` must be a 2D matrix")));
        }
        let shape = m.getattr("T")?.getattr("shape")?;
        let data = m.get_item(&ones)?;
        (shape, ones.get_item(1)?, ones.get_item(0)?, data)
    };
    let others = np.call_method1("not_equal", (&data, 1))?;
    if others.call_method0("any")?.is_truthy()? {
        let bad = data.get_item(others)?.get_item(0)?;
        return Err(err(format!(
            "`{name}` must only contain zeros and ones, but the element {} was found.",
            bad.str()?
        )));
    }
    let int64 = |a: Bound<'_, PyAny>| -> PyResult<Vec<i64>> {
        Ok(a.call_method1("astype", ("int64",))?
            .extract::<PyReadonlyArray1<'_, i64>>()?
            .as_array()
            .to_vec())
    };
    let (num_rows, num_cols): (usize, usize) = shape.extract()?;
    let mut columns = vec![Vec::new(); num_cols];
    for (r, c) in int64(rows)?.into_iter().zip(int64(cols)?) {
        columns[c as usize].push(r as usize);
    }
    Ok((num_rows, columns))
}

/// A number for all of `n` items, or an array of one each.
fn per_item(
    x: Option<&Bound<'_, PyAny>>,
    default: f64,
    n: usize,
    name: &str,
    item: &str,
) -> PyResult<Vec<f64>> {
    let Some(x) = x else {
        return Ok(vec![default; n]);
    };
    // Older NumPy converts an array of one item to a number too, whatever `n` is.
    let is_array = x
        .getattr("ndim")
        .and_then(|d| d.extract::<usize>())
        .is_ok_and(|d| d > 0);
    if !is_array && let Ok(v) = x.extract::<f64>() {
        return Ok(vec![v; n]);
    }
    let arr = x
        .py()
        .import("numpy")?
        .call_method1("asarray", (x, "float64"))?;
    let v = arr
        .extract::<PyReadonlyArray1<'_, f64>>()
        .map_err(|_| err(format!("`{name}` must be a number or a 1D array")))?
        .as_array()
        .to_vec();
    if v.len() != n {
        return Err(err(format!(
            "`{name}` has length {} but there are {n} {item}s in the check matrix",
            v.len()
        )));
    }
    Ok(v)
}

fn load(text: &str, correlations: bool) -> PyResult<Matching> {
    let dem: Dem = text.parse().map_err(err)?;
    let mut inner = if correlations {
        rust_matching::Matching::from_dem_with_correlations(&dem)
    } else {
        rust_matching::Matching::from_dem(&dem)
    }
    .map_err(err)?;
    inner.prepare().map_err(err)?;
    Ok(Matching { inner })
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Matching>()?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
