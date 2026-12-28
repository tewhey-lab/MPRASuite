//! Python bindings: `mprasuite._native`. Each area registers its own functions.
use pyo3::prelude::*;

mod count_py;
mod match_py;
mod stats_py;

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    match_py::register(m)?;
    count_py::register(m)?;
    stats_py::register(m)?;
    Ok(())
}
