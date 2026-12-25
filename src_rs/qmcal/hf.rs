use crate::base::{Basis, Coefs, Mole};
use crate::qmcal::guess::Guess;
use numpy::{IntoPyArray, PyArray2, PyArrayMethods};
use pyo3::prelude::*;
use rswfn_api;

/// RHF（闭壳层 Hartree-Fock）计算结果
#[pyclass]
pub struct RhfRes {
    core: rswfn_api::qmcal::hf::RhfRes,
}

#[pymethods]
impl RhfRes {
    /// 电子能量（Hartree）
    #[getter]
    pub fn ele_eng(&self) -> f64 {
        self.core.ele_eng
    }

    /// 核-核排斥能（Hartree）
    #[getter]
    pub fn nuc_eng(&self) -> f64 {
        self.core.nuc_eng
    }

    /// 是否自洽收敛
    #[getter]
    pub fn converged(&self) -> bool {
        self.core.converged
    }

    /// 实际迭代次数
    #[getter]
    pub fn niter(&self) -> usize {
        self.core.niter
    }

    /// 最后一次迭代的能量变化（Hartree）
    #[getter]
    pub fn delta_eng(&self) -> f64 {
        self.core.delta_eng
    }

    /// 各阶段耗时（秒），依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造]
    #[getter]
    pub fn times(&self) -> Vec<f64> {
        self.core.times.iter().map(|t| t.as_secs_f64()).collect()
    }

    /// 单电子积分耗时（秒）
    #[getter]
    pub fn time_int1e(&self) -> f64 {
        self.core.times[0].as_secs_f64()
    }

    /// 双电子积分耗时（秒）
    #[getter]
    pub fn time_int2e(&self) -> f64 {
        self.core.times[1].as_secs_f64()
    }

    /// 自洽场迭代总耗时（秒）
    #[getter]
    pub fn time_scf(&self) -> f64 {
        self.core.times[2].as_secs_f64()
    }

    /// 构建 J/K 矩阵耗时（秒）
    #[getter]
    pub fn time_jk(&self) -> f64 {
        self.core.times[3].as_secs_f64()
    }

    /// 分子轨道系数
    #[getter]
    pub fn coefs(&self) -> Coefs {
        Coefs {
            core: self.core.coefs.clone(),
        }
    }

    /// 基组信息
    #[getter]
    pub fn basis(&self) -> Basis {
        Basis {
            core: self.core.basis.clone(),
        }
    }

    /// 实际使用的积分形式
    #[getter]
    pub fn form(&self) -> String {
        self.core.form.clone()
    }

    /// 分子总能量（电子能量 + 核排斥能）
    pub fn total_eng(&self) -> f64 {
        self.core.total_eng()
    }
}

/// UHF（无限制 Hartree-Fock）计算结果
#[pyclass]
pub struct UhfRes {
    core: rswfn_api::qmcal::hf::UhfRes,
}

#[pymethods]
impl UhfRes {
    /// 电子能量（Hartree）
    #[getter]
    pub fn ele_eng(&self) -> f64 {
        self.core.ele_eng
    }

    /// 核-核排斥能（Hartree）
    #[getter]
    pub fn nuc_eng(&self) -> f64 {
        self.core.nuc_eng
    }

    /// 是否自洽收敛
    #[getter]
    pub fn converged(&self) -> bool {
        self.core.converged
    }

    /// 实际迭代次数
    #[getter]
    pub fn niter(&self) -> usize {
        self.core.niter
    }

    /// 最后一次迭代的能量变化（Hartree）
    #[getter]
    pub fn delta_eng(&self) -> f64 {
        self.core.delta_eng
    }

    /// 各阶段耗时（秒），依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造]
    #[getter]
    pub fn times(&self) -> Vec<f64> {
        self.core.times.iter().map(|t| t.as_secs_f64()).collect()
    }

    /// 单电子积分耗时（秒）
    #[getter]
    pub fn time_int1e(&self) -> f64 {
        self.core.times[0].as_secs_f64()
    }

    /// 双电子积分耗时（秒）
    #[getter]
    pub fn time_int2e(&self) -> f64 {
        self.core.times[1].as_secs_f64()
    }

    /// 自洽场迭代总耗时（秒）
    #[getter]
    pub fn time_scf(&self) -> f64 {
        self.core.times[2].as_secs_f64()
    }

    /// 构建 J/K 矩阵耗时（秒）
    #[getter]
    pub fn time_jk(&self) -> f64 {
        self.core.times[3].as_secs_f64()
    }

    /// 分子轨道系数
    #[getter]
    pub fn coefs(&self) -> Coefs {
        Coefs {
            core: self.core.coefs.clone(),
        }
    }

    /// 基组信息
    #[getter]
    pub fn basis(&self) -> Basis {
        Basis {
            core: self.core.basis.clone(),
        }
    }

    /// 实际使用的积分形式
    #[getter]
    pub fn form(&self) -> String {
        self.core.form.clone()
    }

    /// α 电子数
    #[getter]
    pub fn nela(&self) -> usize {
        self.core.nela
    }

    /// β 电子数
    #[getter]
    pub fn nelb(&self) -> usize {
        self.core.nelb
    }

    /// 分子总能量（电子能量 + 核排斥能）
    pub fn total_eng(&self) -> f64 {
        self.core.total_eng()
    }

    /// 自旋多重度 `2S + 1`
    pub fn multip(&self) -> usize {
        self.core.multip()
    }
}

/// RHF（闭壳层 Hartree-Fock）计算器
#[pyclass]
pub struct RHF {
    mole: Mole,
    guess: rswfn_api::qmcal::guess::Guess,
    opt_max_iter: Option<usize>,
    opt_tol: Option<f64>,
    opt_screen: Option<f64>,
    opt_max_mem: Option<usize>,
}

impl RHF {
    fn caler(&self) -> rswfn_api::qmcal::hf::RHF<'_> {
        let mut caler = rswfn_api::qmcal::hf::RHF::new(&self.mole.core, self.guess);
        if let Some(value) = self.opt_max_iter {
            caler.max_iter = value;
        }
        if let Some(value) = self.opt_tol {
            caler.tol = value;
        }
        if let Some(value) = self.opt_screen {
            caler.screen = value;
        }
        if let Some(value) = self.opt_max_mem {
            caler.max_mem = value;
        }
        caler
    }
}

#[pymethods]
impl RHF {
    /// 创建一个新的 RHF 计算器
    ///
    /// # 参数
    /// * `mole` - 分子对象
    /// * `guess` - SCF 初猜方法
    #[new]
    pub fn new(mole: Mole, guess: Guess) -> Self {
        Self {
            mole,
            guess: guess.to_core(),
            opt_max_iter: None,
            opt_tol: None,
            opt_screen: None,
            opt_max_mem: None,
        }
    }

    /// 执行 RHF 自洽场计算
    pub fn run(&self) -> RhfRes {
        RhfRes {
            core: self.caler().run(),
        }
    }

    /// 核-核排斥能（Hartree）
    pub fn nuc_eng(&self) -> f64 {
        self.caler().nuc_eng()
    }

    /// SCF 初猜方法
    #[getter]
    pub fn guess(&self) -> Guess {
        Guess::from_core(self.guess)
    }
    #[setter]
    pub fn set_guess(&mut self, value: Guess) {
        self.guess = value.to_core();
    }

    /// 最大 SCF 迭代次数
    #[getter]
    pub fn max_iter(&self) -> usize {
        self.caler().max_iter
    }
    #[setter]
    pub fn set_max_iter(&mut self, value: usize) {
        self.opt_max_iter = Some(value);
    }

    /// SCF 收敛阈值（能量变化）
    #[getter]
    pub fn tol(&self) -> f64 {
        self.caler().tol
    }
    #[setter]
    pub fn set_tol(&mut self, value: f64) {
        self.opt_tol = Some(value);
    }

    /// 双电子积分 screening 阈值
    #[getter]
    pub fn screen(&self) -> f64 {
        self.caler().screen
    }
    #[setter]
    pub fn set_screen(&mut self, value: f64) {
        self.opt_screen = Some(value);
    }

    /// 内存上限（字节）
    #[getter]
    pub fn max_mem(&self) -> usize {
        self.caler().max_mem
    }
    #[setter]
    pub fn set_max_mem(&mut self, value: usize) {
        self.opt_max_mem = Some(value);
    }
}

/// UHF（无限制 Hartree-Fock）计算器
#[pyclass]
pub struct UHF {
    mole: Mole,
}

impl UHF {
    fn caler(&self) -> rswfn_api::qmcal::hf::UHF<'_> {
        rswfn_api::qmcal::hf::UHF::new(&self.mole.core)
    }
}

#[pymethods]
impl UHF {
    /// 创建 UHF 计算器
    ///
    /// ## 参数
    /// - `mole`: 分子对象
    #[new]
    pub fn new(mole: Mole) -> Self {
        Self { mole }
    }

    /// 执行无限制 Hartree-Fock 计算
    pub fn run(&self) -> UhfRes {
        UhfRes {
            core: self.caler().run(),
        }
    }
}

/// 由轨道系数构造闭壳层密度矩阵
#[pyfunction]
pub fn calc_rdmat(
    py: Python,
    nele: usize,
    cmat: Bound<'_, PyArray2<f64>>,
) -> Py<PyArray2<f64>> {
    let cmat = cmat.readonly().as_array().to_owned();
    rswfn_api::qmcal::hf::calc_rdmat(nele, &cmat)
        .into_pyarray(py)
        .unbind()
}

/// 由 α/β 轨道系数构造开壳层密度矩阵
#[pyfunction]
pub fn calc_udmat(
    py: Python,
    nele: [usize; 2],
    cmat_a: Bound<'_, PyArray2<f64>>,
    cmat_b: Bound<'_, PyArray2<f64>>,
) -> (Py<PyArray2<f64>>, Py<PyArray2<f64>>) {
    let coe_a = cmat_a.readonly().as_array().to_owned();
    let coe_b = cmat_b.readonly().as_array().to_owned();
    let cmats = [&coe_a, &coe_b];
    let [dmat_a, dmat_b] = rswfn_api::qmcal::hf::calc_udmat(nele, cmats);
    (
        dmat_a.into_pyarray(py).unbind(),
        dmat_b.into_pyarray(py).unbind(),
    )
}

/// 计算闭壳层电子能量
#[pyfunction]
pub fn rhf_ele_eng(
    dmat: Bound<'_, PyArray2<f64>>,
    hmat: Bound<'_, PyArray2<f64>>,
    fmat: Bound<'_, PyArray2<f64>>,
) -> f64 {
    let dmat = dmat.readonly().as_array().to_owned();
    let hmat = hmat.readonly().as_array().to_owned();
    let fmat = fmat.readonly().as_array().to_owned();
    rswfn_api::qmcal::hf::rhf_ele_eng(&dmat, &hmat, &fmat)
}

/// 计算开壳层（无限制）电子能量
#[pyfunction]
pub fn uhf_ele_eng(
    dmat_a: Bound<'_, PyArray2<f64>>,
    dmat_b: Bound<'_, PyArray2<f64>>,
    tmat: Bound<'_, PyArray2<f64>>,
    vmat: Bound<'_, PyArray2<f64>>,
    fmat_a: Bound<'_, PyArray2<f64>>,
    fmat_b: Bound<'_, PyArray2<f64>>,
) -> [f64; 2] {
    let dmat_a = dmat_a.readonly().as_array().to_owned();
    let dmat_b = dmat_b.readonly().as_array().to_owned();
    let tmat = tmat.readonly().as_array().to_owned();
    let vmat = vmat.readonly().as_array().to_owned();
    let fmat_a = fmat_a.readonly().as_array().to_owned();
    let fmat_b = fmat_b.readonly().as_array().to_owned();
    let dmat = [dmat_a, dmat_b];
    let fmat = [fmat_a, fmat_b];
    rswfn_api::qmcal::hf::uhf_ele_eng(&dmat, &tmat, &vmat, &fmat)
}

/// 在父模块中注册 `hf` 子模块。
pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "hf")?;
    m.add_class::<RHF>()?;
    m.add_class::<RhfRes>()?;
    m.add_class::<UHF>()?;
    m.add_class::<UhfRes>()?;
    m.add_function(wrap_pyfunction!(calc_rdmat, &m)?)?;
    m.add_function(wrap_pyfunction!(calc_udmat, &m)?)?;
    m.add_function(wrap_pyfunction!(rhf_ele_eng, &m)?)?;
    m.add_function(wrap_pyfunction!(uhf_ele_eng, &m)?)?;
    parent_module.add_submodule(&m)
}
