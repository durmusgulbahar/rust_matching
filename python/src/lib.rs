//! Python bindings of rust_matching: `import rust_matching`.
//!
//! `Matching` follows PyMatching's `Matching` (the same names, arguments and NumPy
//! arrays), so code written for PyMatching ports by changing the import. Decoding runs
//! without the GIL.

use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rust_matching::{Dem, MAX_BATCH_OUTPUT, MAX_PACKED_OBSERVABLES, MergeStrategy};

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

/// A 1D or 2D array of bool or integers as uint8, 1 where it is not zero (a cast would
/// turn 256 into 0).
fn as_u8<'py>(x: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    let np = x.py().import("numpy")?;
    let arr = np.call_method1("asarray", (x,))?;
    if arr.getattr("dtype")?.str()? == "uint8" {
        Ok(arr)
    } else {
        arr.call_method1("__ne__", (0,))?
            .call_method1("astype", (np.getattr("uint8")?,))
    }
}

fn events_of(row: impl Iterator<Item = u8>) -> Vec<usize> {
    row.enumerate()
        .filter(|&(_, v)| v != 0)
        .map(|(i, _)| i)
        .collect()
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

    /// One shot: predicted observables as indices, and the weight if asked.
    fn decode_events(
        &mut self,
        events: &[usize],
        correlated: bool,
        weight: bool,
    ) -> Result<(Vec<usize>, f64), rust_matching::Error> {
        let m = &mut self.inner;
        if m.num_observables() <= 64 {
            let (mask, w) = if correlated {
                m.decode_correlated_with_weight(events)?
            } else {
                m.decode_with_weight(events)?
            };
            return Ok(((0..64).filter(|k| mask >> k & 1 == 1).collect(), w));
        }
        if weight {
            return Err(rust_matching::Error::Unsupported(
                "the solution weight is not given for more than 64 observables".into(),
            ));
        }
        let obs = if correlated {
            m.decode_to_observables_correlated(events)?
        } else {
            m.decode_to_observables(events)?
        };
        Ok((obs, f64::NAN))
    }
}

#[pymethods]
impl Matching {
    /// An empty graph, to fill with `add_edge` and `add_boundary_edge`.
    #[new]
    fn new() -> Matching {
        Matching {
            inner: rust_matching::Matching::new(),
        }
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
    /// solution weight with `return_weight=True`.
    #[pyo3(signature = (syndrome, *, return_weight = false, enable_correlations = false))]
    fn decode<'py>(
        &mut self,
        py: Python<'py>,
        syndrome: &Bound<'py, PyAny>,
        return_weight: bool,
        enable_correlations: bool,
    ) -> PyResult<Bound<'py, PyAny>> {
        let width = self.dense_width()?;
        let arr = as_u8(syndrome)?;
        let row: PyReadonlyArray1<'_, u8> = arr
            .extract()
            .map_err(|_| err("expected a 1D syndrome array"))?;
        let events = events_of(row.as_array().iter().copied());
        let (obs, w) = py
            .detach(|| self.decode_events(&events, enable_correlations, return_weight))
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
        bit_packed_predictions = false, enable_correlations = false))]
    fn decode_batch<'py>(
        &mut self,
        py: Python<'py>,
        shots: &Bound<'py, PyAny>,
        return_weights: bool,
        bit_packed_shots: bool,
        bit_packed_predictions: bool,
        enable_correlations: bool,
    ) -> PyResult<Bound<'py, PyAny>> {
        let width = self.dense_width()?;
        let arr = as_u8(shots)?;
        let rows: PyReadonlyArray2<'_, u8> = arr
            .extract()
            .map_err(|_| err("expected a 2D array of shots"))?;
        let view = rows.as_array();
        let (num_shots, cols) = view.dim();
        let packed_width = width.div_ceil(8);
        let out_width = if bit_packed_predictions {
            packed_width
        } else {
            width
        };
        if num_shots
            .checked_mul(out_width)
            .is_none_or(|n| n > MAX_BATCH_OUTPUT.max(view.len()))
        {
            return Err(err(format!(
                "the predictions of {num_shots} shots, {out_width} bytes each, take too much \
                 memory: decode them in smaller batches"
            )));
        }
        let mut weights = Vec::new();
        let packed: Vec<u8> = if bit_packed_shots && !return_weights {
            // Bits past the graph's nodes in a shot's last byte are padding.
            let nodes = self.inner.num_nodes();
            let bits = if cols == nodes.div_ceil(8) {
                nodes
            } else {
                cols * 8
            };
            let data = view.as_standard_layout();
            let data = data.as_slice().unwrap();
            if num_shots == 0 {
                Vec::new()
            } else {
                let c = enable_correlations;
                py.detach(|| {
                    if c {
                        self.inner.decode_batch_correlated(data, bits)
                    } else {
                        self.inner.decode_batch(data, bits)
                    }
                })
                .map_err(err)?
            }
        } else {
            let mut out = vec![0u8; num_shots * packed_width];
            py.detach(|| -> Result<(), rust_matching::Error> {
                for (s, row) in view.outer_iter().enumerate() {
                    let events = if bit_packed_shots {
                        events_of((0..cols * 8).map(|d| row[d / 8] >> (d % 8) & 1))
                    } else {
                        events_of(row.iter().copied())
                    };
                    let (obs, w) =
                        self.decode_events(&events, enable_correlations, return_weights)?;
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
    #[pyo3(signature = (syndrome, *, enable_correlations = false))]
    fn decode_to_edges_array<'py>(
        &mut self,
        py: Python<'py>,
        syndrome: &Bound<'py, PyAny>,
        enable_correlations: bool,
    ) -> PyResult<Bound<'py, PyArray2<i64>>> {
        let arr = as_u8(syndrome)?;
        let row: PyReadonlyArray1<'_, u8> = arr
            .extract()
            .map_err(|_| err("expected a 1D syndrome array"))?;
        let events = events_of(row.as_array().iter().copied());
        let edges = py
            .detach(|| {
                if enable_correlations {
                    self.inner.decode_to_edges_correlated(&events)
                } else {
                    self.inner.decode_to_edges(&events)
                }
            })
            .map_err(err)?;
        Ok(Array2::from_shape_fn((edges.len(), 2), |(i, j)| {
            let (u, v) = edges[i];
            if j == 0 {
                u as i64
            } else {
                v.map_or(-1, |v| v as i64)
            }
        })
        .into_pyarray(py))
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
