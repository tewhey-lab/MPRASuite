//! `mprasuite._native.stats_*`: arrays in, arrays out. `mprasuite.deseq` is the public interface.
use mpra_stats::statistics::{self, Adjustment};
use mpra_stats::{Counts, Design, FitType, Matrix, Results};
use numpy::{
    IntoPyArray, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(stats_size_factors, m)?)?;
    m.add_function(wrap_pyfunction!(stats_dispersions, m)?)?;
    m.add_function(wrap_pyfunction!(stats_wald, m)?)?;
    m.add_function(wrap_pyfunction!(stats_p_adjust, m)?)?;
    m.add_function(wrap_pyfunction!(stats_density_mode, m)?)?;
    m.add_function(wrap_pyfunction!(stats_paired_t_test, m)?)?;
    m.add_function(wrap_pyfunction!(stats_log2, m)?)?;
    m.add_class::<StatsWaldFit>()
}

fn value_error(error: anyhow::Error) -> PyErr {
    PyValueError::new_err(format!("{error:#}"))
}

/// Run `work` without the GIL on `threads` threads, 0 meaning all that are available.
fn compute<T: Send>(py: Python, threads: usize, work: impl FnOnce() -> anyhow::Result<T> + Send) -> PyResult<T> {
    py.detach(|| mpra_stats::with_threads(threads, work)).map_err(value_error)
}

fn counts_of<'a>(array: &'a PyReadonlyArray2<f64>) -> PyResult<Counts<'a>> {
    let (genes, samples) = (array.shape()[0], array.shape()[1]);
    Counts::new(array.as_slice()?, genes, samples).map_err(value_error)
}

fn design_of(array: &PyReadonlyArray2<f64>, samples: usize) -> PyResult<Design> {
    let view = array.as_array();
    if view.nrows() != samples {
        let message = format!("design: {} rows for {samples} samples", view.nrows());
        return Err(PyValueError::new_err(message));
    }
    Design::new(Matrix::from_fn(view.nrows(), view.ncols(), |i, j| view[(i, j)])).map_err(value_error)
}

#[pyfunction]
fn stats_size_factors<'py>(py: Python<'py>, counts: PyReadonlyArray2<f64>) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let factors = mpra_stats::estimate_size_factors(&counts_of(&counts)?).map_err(value_error)?;
    Ok(factors.into_pyarray(py))
}

#[pyfunction]
fn stats_dispersions<'py>(
    py: Python<'py>, counts: PyReadonlyArray2<f64>, size_factors: PyReadonlyArray1<f64>, design: PyReadonlyArray2<f64>,
    fit_type: &str, threads: usize,
) -> PyResult<Bound<'py, PyDict>> {
    let fit_type = match fit_type {
        "local" => FitType::Local,
        "mean" => FitType::Mean,
        other => return Err(PyValueError::new_err(format!("fit_type must be local or mean, not {other:?}"))),
    };
    let counts = counts_of(&counts)?;
    let size_factors = size_factors.as_slice()?;
    counts.check_size_factors(size_factors).map_err(value_error)?;
    let design = design_of(&design, counts.samples)?;
    let d = compute(py, threads, || mpra_stats::estimate_dispersions(&counts, size_factors, &design, fit_type))?;
    let result = PyDict::new(py);
    result.set_item("base_mean", d.base_mean.into_pyarray(py))?;
    result.set_item("base_var", d.base_var.into_pyarray(py))?;
    result.set_item("gene_est", d.gene_est.into_pyarray(py))?;
    result.set_item("gene_iterations", d.gene_iterations.into_pyarray(py))?;
    result.set_item("fit", d.fit.into_pyarray(py))?;
    result.set_item("map", d.map.into_pyarray(py))?;
    result.set_item("map_iterations", d.map_iterations.into_pyarray(py))?;
    result.set_item("final", d.final_.into_pyarray(py))?;
    result.set_item("outlier", d.outlier.into_pyarray(py))?;
    result.set_item("prior_var", d.prior_var)?;
    result.set_item("var_log_disp_ests", d.var_log_disp_ests)?;
    Ok(result)
}

#[pyclass(frozen)]
struct StatsWaldFit {
    fit: mpra_stats::WaldFit,
    threads: usize,
}

#[pyfunction]
fn stats_wald(
    py: Python, counts: PyReadonlyArray2<f64>, size_factors: PyReadonlyArray1<f64>, dispersions: PyReadonlyArray1<f64>,
    design: PyReadonlyArray2<f64>, threads: usize,
) -> PyResult<StatsWaldFit> {
    let counts = counts_of(&counts)?;
    let size_factors = size_factors.as_slice()?;
    counts.check_size_factors(size_factors).map_err(value_error)?;
    let dispersions = dispersions.as_slice()?;
    if dispersions.len() != counts.genes {
        let message = format!("dispersions: {} values for {} rows of counts", dispersions.len(), counts.genes);
        return Err(PyValueError::new_err(message));
    }
    let design = design_of(&design, counts.samples)?;
    let fit = compute(py, threads, || mpra_stats::WaldFit::new(&counts, size_factors, dispersions, design))?;
    Ok(StatsWaldFit { fit, threads })
}

type Column<'py> = Bound<'py, PyArray1<f64>>;
type Columns<'py> = (Column<'py>, Column<'py>, Column<'py>, Column<'py>);

/// (log2 fold change, standard error, statistic, p-value)
fn columns<'py>(py: Python<'py>, r: Results) -> Columns<'py> {
    (r.lfc.into_pyarray(py), r.se.into_pyarray(py), r.stat.into_pyarray(py), r.pvalue.into_pyarray(py))
}

#[pymethods]
impl StatsWaldFit {
    fn beta<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.by_gene(py, &self.fit.beta)
    }

    fn beta_se<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.by_gene(py, &self.fit.beta_se)
    }

    fn iterations<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u32>> {
        PyArray1::from_slice(py, &self.fit.iterations)
    }

    fn converged<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<bool>> {
        PyArray1::from_slice(py, &self.fit.converged)
    }

    fn optimised<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<bool>> {
        PyArray1::from_slice(py, &self.fit.optimised)
    }

    #[pyo3(signature = (index, samples=None))]
    fn coefficient<'py>(
        &self, py: Python<'py>, index: usize, samples: Option<PyReadonlyArray1<bool>>,
    ) -> PyResult<Columns<'py>> {
        let samples = samples.as_ref().map(|s| s.as_slice()).transpose()?;
        Ok(columns(py, self.fit.coefficient(index, samples).map_err(value_error)?))
    }

    fn contrast<'py>(&self, py: Python<'py>, weights: PyReadonlyArray1<f64>) -> PyResult<Columns<'py>> {
        let weights = weights.as_slice()?;
        Ok(columns(py, compute(py, self.threads, || self.fit.contrast(weights))?))
    }
}

impl StatsWaldFit {
    fn by_gene<'py>(&self, py: Python<'py>, values: &[f64]) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let p = self.fit.coefficients();
        PyArray1::from_slice(py, values).reshape([values.len() / p, p])
    }
}

#[pyfunction]
fn stats_p_adjust<'py>(
    py: Python<'py>, pvalues: PyReadonlyArray1<f64>, method: &str,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let method = match method {
        "BH" => Adjustment::BenjaminiHochberg,
        "bonferroni" => Adjustment::Bonferroni,
        _ => return Err(PyValueError::new_err(format!("p_adjust: unknown method {method:?}; use BH or bonferroni"))),
    };
    Ok(statistics::p_adjust(pvalues.as_slice()?, method).into_pyarray(py))
}

#[pyfunction]
fn stats_density_mode(values: PyReadonlyArray1<f64>) -> PyResult<f64> {
    statistics::density_mode(values.as_slice()?).map_err(value_error)
}

#[pyfunction]
fn stats_log2<'py>(py: Python<'py>, values: PyReadonlyArray1<f64>) -> PyResult<Column<'py>> {
    let logarithms: Vec<f64> = values.as_slice()?.iter().map(|&x| mpra_stats::log2(x)).collect();
    Ok(logarithms.into_pyarray(py))
}

#[pyfunction]
fn stats_paired_t_test<'py>(
    py: Python<'py>, a: PyReadonlyArray2<f64>, b: PyReadonlyArray2<f64>,
) -> PyResult<(Column<'py>, Column<'py>)> {
    if a.shape() != b.shape() {
        let message = format!("paired_t_test: shapes {:?} and {:?} differ", a.shape(), b.shape());
        return Err(PyValueError::new_err(message));
    }
    let pairs = a.shape()[1];
    if pairs == 0 {
        let n = a.shape()[0];
        return Ok((vec![f64::NAN; n].into_pyarray(py), vec![f64::NAN; n].into_pyarray(py)));
    }
    let (statistic, pvalue): (Vec<f64>, Vec<f64>) = a
        .as_slice()?
        .chunks(pairs)
        .zip(b.as_slice()?.chunks(pairs))
        .map(|(a, b)| statistics::paired_t_test(a, b))
        .unzip();
    Ok((statistic.into_pyarray(py), pvalue.into_pyarray(py)))
}
