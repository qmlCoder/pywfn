use crate::base::Mole;
use numpy::{IntoPyArray, PyArray2, PyArrayMethods};
use pyo3::prelude::*;
use rswfn_api;

/// SCF 初猜方法
#[pyclass(eq, eq_int, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Guess {
    /// 叠加原子密度（SAD-style）
    Sad,
    /// 核心哈密顿量（1e / core / bare-nuclei）初猜
    Hcore,
}

impl Guess {
    /// 转换成 rswfn 对应的枚举值
    pub(crate) fn to_core(&self) -> rswfn_api::qmcal::guess::Guess {
        match self {
            Guess::Sad => rswfn_api::qmcal::guess::Guess::Sad,
            Guess::Hcore => rswfn_api::qmcal::guess::Guess::Hcore,
        }
    }

    /// 由 rswfn 的枚举值构造
    pub(crate) fn from_core(core: rswfn_api::qmcal::guess::Guess) -> Self {
        match core {
            rswfn_api::qmcal::guess::Guess::Sad => Guess::Sad,
            rswfn_api::qmcal::guess::Guess::Hcore => Guess::Hcore,
        }
    }
}

#[pymethods]
impl Guess {
    /// 由名称解析（接受 `sad`、`hcore`/`1e`/`core`/`bare-nuclei`）
    #[staticmethod]
    pub fn from_name(name: &str) -> Option<Self> {
        rswfn_api::qmcal::guess::Guess::from_name(name).map(Self::from_core)
    }

    /// 初猜方法名称
    pub fn name(&self) -> String {
        self.to_core().name().to_string()
    }

    /// 生成闭壳层（自旋求和）初猜密度矩阵
    pub fn dmat(
        &self,
        py: Python,
        smat: Bound<'_, PyArray2<f64>>,
        hmat: Bound<'_, PyArray2<f64>>,
        ao_atm: Vec<usize>,
        nucs: Vec<usize>,
        nele: usize,
    ) -> Py<PyArray2<f64>> {
        let smat = smat.readonly().as_array().to_owned();
        let hmat = hmat.readonly().as_array().to_owned();
        self.to_core()
            .dmat(&smat, &hmat, &ao_atm, &nucs, nele)
            .into_pyarray(py)
            .unbind()
    }

    /// 生成开壳层 α/β 初猜密度矩阵
    pub fn udmat(
        &self,
        py: Python,
        smat: Bound<'_, PyArray2<f64>>,
        hmat: Bound<'_, PyArray2<f64>>,
        ao_atm: Vec<usize>,
        nucs: Vec<usize>,
        nela: usize,
        nelb: usize,
    ) -> (Py<PyArray2<f64>>, Py<PyArray2<f64>>) {
        let smat = smat.readonly().as_array().to_owned();
        let hmat = hmat.readonly().as_array().to_owned();
        let [dmat_a, dmat_b] = self.to_core().udmat(&smat, &hmat, &ao_atm, &nucs, nela, nelb);
        (
            dmat_a.into_pyarray(py).unbind(),
            dmat_b.into_pyarray(py).unbind(),
        )
    }

    /// 返回初猜方法的字符串表示
    pub fn __repr__(&self) -> String {
        format!("Guess.{}", match self {
            Guess::Sad => "Sad",
            Guess::Hcore => "Hcore",
        })
    }
}

/// 返回每个原子轨道所属的原子索引
///
/// ## 参数
/// - `mole`: 分子对象
/// - `form`: 基函数形式（"sph" 或 "car"）
///
/// ## 返回
/// 长度为原子轨道数的列表，每个元素是该轨道所属的原子索引
#[pyfunction]
pub fn ao_owners(mole: Mole, form: String) -> Vec<usize> {
    rswfn_api::qmcal::guess::ao_owners(&mole.core, &form)
}

/// 用叠加原子密度（SAD）方法构造初始密度矩阵
///
/// ## 参数
/// - `smat`: 重叠矩阵（NumPy 二维数组）
/// - `hmat`: 核心哈密顿矩阵（NumPy 二维数组）
/// - `ao_atm`: 每个原子轨道所属的原子索引
/// - `nucs`: 各原子的原子序数
/// - `nele`: 电子数
///
/// ## 返回
/// 初始密度矩阵（NumPy 二维数组）；无法构造时返回 `None`
#[pyfunction]
pub fn sad_dmat(
    py: Python,
    smat: Bound<'_, PyArray2<f64>>,
    hmat: Bound<'_, PyArray2<f64>>,
    ao_atm: Vec<usize>,
    nucs: Vec<usize>,
    nele: usize,
) -> Option<Py<PyArray2<f64>>> {
    let smat = smat.readonly().as_array().to_owned();
    let hmat = hmat.readonly().as_array().to_owned();
    rswfn_api::qmcal::guess::sad_dmat(&smat, &hmat, &ao_atm, &nucs, nele)
        .map(|dmat| dmat.into_pyarray(py).unbind())
}

/// 核心哈密顿量初猜的轨道系数矩阵
#[pyfunction]
pub fn hcore_cmat(
    py: Python,
    smat: Bound<'_, PyArray2<f64>>,
    hmat: Bound<'_, PyArray2<f64>>,
) -> Py<PyArray2<f64>> {
    let smat = smat.readonly().as_array().to_owned();
    let hmat = hmat.readonly().as_array().to_owned();
    rswfn_api::qmcal::guess::hcore_cmat(&smat, &hmat)
        .into_pyarray(py)
        .unbind()
}

/// 核心哈密顿量初猜的闭壳层密度矩阵
#[pyfunction]
pub fn hcore_dmat(
    py: Python,
    smat: Bound<'_, PyArray2<f64>>,
    hmat: Bound<'_, PyArray2<f64>>,
    nele: usize,
) -> Py<PyArray2<f64>> {
    let smat = smat.readonly().as_array().to_owned();
    let hmat = hmat.readonly().as_array().to_owned();
    rswfn_api::qmcal::guess::hcore_dmat(&smat, &hmat, nele)
        .into_pyarray(py)
        .unbind()
}

/// 在父模块中注册 `guess` 子模块。
pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "guess")?;
    m.add_class::<Guess>()?;
    m.add_function(wrap_pyfunction!(ao_owners, &m)?)?;
    m.add_function(wrap_pyfunction!(sad_dmat, &m)?)?;
    m.add_function(wrap_pyfunction!(hcore_cmat, &m)?)?;
    m.add_function(wrap_pyfunction!(hcore_dmat, &m)?)?;
    parent_module.add_submodule(&m)
}
