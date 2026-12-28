//! Bindings of the counting stage. Requests and summaries are JSON; `mprasuite.count` builds and
//! reads them.
use mpra_core::count;
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;

fn error(e: anyhow::Error) -> PyErr {
    PyRuntimeError::new_err(format!("{e:#}"))
}

#[pyfunction]
fn count_barcodes(py: Python<'_>, request: &str) -> PyResult<String> {
    let request: count::BarcodeRequest = serde_json::from_str(request).map_err(|e| error(e.into()))?;
    let summary = py.detach(|| count::count_barcodes(&request)).map_err(error)?;
    serde_json::to_string(&summary).map_err(|e| error(e.into()))
}

#[pyfunction]
fn compile_counts(py: Python<'_>, request: &str) -> PyResult<String> {
    let request: count::CompileRequest = serde_json::from_str(request).map_err(|e| error(e.into()))?;
    let summary = py.detach(|| count::compile_counts(&request)).map_err(error)?;
    serde_json::to_string(&summary).map_err(|e| error(e.into()))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(count_barcodes, m)?)?;
    m.add_function(wrap_pyfunction!(compile_counts, m)?)
}
