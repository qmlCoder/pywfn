use crate::base::Mole;
use ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods};
use pyo3::prelude::*;
use rswfn_api;

fn grids2array3(py: Python, grids: Vec<[f64; 3]>) -> Py<PyArray2<f64>> {
    let ngrid = grids.len();
    Array2::from_shape_vec((ngrid, 3), grids.into_flattened())
        .unwrap()
        .into_pyarray(py)
        .unbind()
}

#[pyclass]
pub struct Calculator {
    pub mole: Mole,
}

impl Calculator {
    /// 创建底层的 `rswfn_api::props::gridprop::dftgrid::Calculator` 实例。
    fn caler(&self) -> rswfn_api::props::gridprop::dftgrid::Calculator<'_> {
        rswfn_api::props::gridprop::dftgrid::Calculator::new(&self.mole.core)
    }
}

#[pymethods]
impl Calculator {
    #[new]
    /// 创建一个新的 DFT 格点计算器。
    ///
    /// * `mole` - 分子对象
    pub fn new(mole: Mole) -> Self {
        Self { mole }
    }

    /// 计算指定原子的 DFT 格点
    ///
    /// ## 参数
    /// - `iatm`: 原子索引
    /// - `nrad`: 径向格点数
    /// - `lsph`: 球面格点等级（NSPH 下标）
    ///
    /// ## 返回
    /// 返回 (格点坐标数组, 权重列表, 各格点的径向半径列表)
    pub fn atm_grids(
        &self,
        py: Python,
        iatm: usize,
        nrad: usize,
        lsph: usize,
    ) -> (Py<PyArray2<f64>>, Py<PyArray1<f64>>, Py<PyArray1<f64>>) {
        let (grids, weits, radii) = self.caler().atm_grids(iatm, nrad, lsph);
        (
            grids2array3(py, grids),
            weits.into_pyarray(py).unbind(),
            radii.into_pyarray(py).unbind(),
        )
    }

    /// 使用 Becke 分区方法把原子权重映射到分子中
    pub fn a2m_weits(
        &self,
        py: Python,
        iatm: usize,
        atm_grids: Vec<[f64; 3]>,
        atm_weits: Vec<f64>,
    ) -> Py<PyArray1<f64>> {
        self.caler()
            .a2m_weits(iatm, &atm_grids, &atm_weits)
            .into_pyarray(py)
            .unbind()
    }

    /// 计算整个分子的 DFT 格点
    ///
    /// ## 返回
    /// 返回 (格点坐标数组, 权重列表, 原子索引列表, 径向半径列表)
    pub fn mol_grids(
        &self,
        py: Python,
        nrad: usize,
        lsph: usize,
    ) -> (
        Py<PyArray2<f64>>,
        Py<PyArray1<f64>>,
        Vec<usize>,
        Py<PyArray1<f64>>,
    ) {
        let (grids, weits, atms, radii) = self.caler().mol_grids(nrad, lsph);
        (
            grids2array3(py, grids),
            weits.into_pyarray(py).unbind(),
            atms,
            radii.into_pyarray(py).unbind(),
        )
    }

    /// 计算分子片段（指定原子集合）的 DFT 格点及权重。
    ///
    /// * `frag` - 片段包含的原子索引列表
    ///
    /// 返回 `(片段格点坐标, 片段格点权重)` 二元组。
    pub fn frag_grids(
        &self,
        py: Python,
        frag: Vec<usize>,
    ) -> (Py<PyArray2<f64>>, Py<PyArray1<f64>>) {
        let (grids, weits) = self.caler().frag_grids(&frag);
        (grids2array3(py, grids), weits.into_pyarray(py).unbind())
    }

    /// 按元素类型（核电荷数）计算 DFT 格点
    ///
    /// ## 参数
    /// - `nuc`: 原子序数
    /// - `nrad`: 径向格点数
    /// - `lsph`: 球面格点等级（NSPH 下标）
    ///
    /// ## 返回
    /// 返回 (格点坐标数组, 权重列表)
    pub fn elm_grids(
        &self,
        py: Python,
        nuc: usize,
        nrad: usize,
        lsph: usize,
    ) -> (Py<PyArray2<f64>>, Vec<f64>) {
        let (grids, weits) = self.caler().elm_grids(nuc, nrad, lsph);
        (grids2array3(py, grids), weits)
    }
}

#[pyfunction]
pub fn rad_grids(
    py: Python,
    R: f64,
    nrad: usize,
) -> PyResult<(Py<PyArray1<f64>>, Py<PyArray1<f64>>)> {
    let (grids, weits) = rswfn_api::props::gridprop::dftgrid::rad_grids(R, nrad);
    Ok((
        grids.into_pyarray(py).unbind(),
        weits.into_pyarray(py).unbind(),
    ))
}

pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "dftgrid")?;
    m.add_class::<Calculator>()?;
    m.add_function(wrap_pyfunction!(rad_grids, &m)?)?;
    parent_module.add_submodule(&m)
}
