use mpra_core::matcher::{run, Options};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;

/// Build a dictionary. Options and result are JSON; see `mpra_core::matcher`.
#[pyfunction]
fn run_match(py: Python<'_>, options: &str) -> PyResult<String> {
    let options: Options = serde_json::from_str(options).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let summary = py.detach(|| run(&options)).map_err(|e| PyRuntimeError::new_err(format!("{e:#}")))?;
    serde_json::to_string(&summary).map_err(|e| PyRuntimeError::new_err(e.to_string()))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(run_match, m)?)
}
