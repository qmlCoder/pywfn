use crate::base::Mole;
use crate::rsxcs::XcFunc as PyXcFunc;
use numpy::{IntoPyArray, PyArray2};
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use rswfn_api;
use rswfn_api::qmcal::pi_ks::PiConstraint as CorePiConstraint;
use rswfn_api::rsxcs::XcFunc as CoreXcFunc;
use std::sync::Arc;

/// π 电子块：块内原子共享离域子空间
#[pyclass]
#[derive(Clone)]
pub struct PiBlock {
    core: rswfn_api::qmcal::pi_ks::PiBlock,
}

#[pymethods]
impl PiBlock {
    /// 用原子列表创建块（电子数由 MOCV π 布居决定）
    #[new]
    pub fn new(atoms: Vec<usize>) -> Self {
        Self {
            core: rswfn_api::qmcal::pi_ks::PiBlock::new(atoms),
        }
    }

    /// 用原子列表与显式总电子数创建块
    #[staticmethod]
    pub fn with_electrons(atoms: Vec<usize>, electrons: f64) -> Self {
        Self {
            core: rswfn_api::qmcal::pi_ks::PiBlock::with_electrons(atoms, electrons),
        }
    }

    /// 块内原子索引
    #[getter]
    pub fn atoms(&self) -> Vec<usize> {
        self.core.atoms.clone()
    }

    /// 显式块电子数；`None` 表示由 MOCV π 布居决定
    #[getter]
    pub fn electrons(&self) -> Option<f64> {
        self.core.electrons
    }
}

/// π 电子自洽场的约束方式
#[pyclass]
#[derive(Clone)]
pub struct PiConstraint {
    pub(crate) core: CorePiConstraint,
}

#[pymethods]
impl PiConstraint {
    /// 不约束：所有原子的 π 电子都可在 π 子空间内自由离域
    #[classattr]
    pub fn Free() -> Self {
        Self {
            core: CorePiConstraint::Free,
        }
    }

    /// 所有原子的 π 电子都定域在各自原子上
    #[classattr]
    pub fn Atomic() -> Self {
        Self {
            core: CorePiConstraint::Atomic,
        }
    }

    /// 按原子指定是否允许离域
    #[staticmethod]
    pub fn Selective(interact: Vec<bool>) -> Self {
        Self {
            core: CorePiConstraint::Selective(interact),
        }
    }

    /// 多块约束
    #[staticmethod]
    pub fn Blocks(blocks: Vec<PyRef<'_, PiBlock>>) -> Self {
        Self {
            core: CorePiConstraint::Blocks(blocks.iter().map(|b| b.core.clone()).collect()),
        }
    }

    /// 由逐原子的“是否与其他原子相互作用”开关构造约束
    #[staticmethod]
    pub fn from_interact(interact: Vec<bool>) -> Self {
        Self {
            core: CorePiConstraint::from_interact(&interact),
        }
    }

    pub fn __repr__(&self) -> String {
        format!("PiConstraint({})", self.core)
    }
}

/// 单次约束 π-SCF 的结果
#[pyclass]
pub struct PiKsResult {
    core: Arc<rswfn_api::qmcal::pi_ks::PiKsResult>,
}

impl PiKsResult {
    fn new(core: rswfn_api::qmcal::pi_ks::PiKsResult) -> Self {
        Self {
            core: Arc::new(core),
        }
    }
}

#[pymethods]
impl PiKsResult {
    /// 约束方式
    #[getter]
    pub fn constraint(&self) -> PiConstraint {
        PiConstraint {
            core: self.core.constraint.clone(),
        }
    }

    #[getter]
    pub fn converged(&self) -> bool {
        self.core.converged
    }

    #[getter]
    pub fn niter(&self) -> usize {
        self.core.niter
    }

    #[getter]
    pub fn delta_eng(&self) -> f64 {
        self.core.delta_eng
    }

    #[getter]
    pub fn e_emb(&self) -> f64 {
        self.core.e_emb
    }

    #[getter]
    pub fn e_core(&self) -> f64 {
        self.core.e_core
    }

    #[getter]
    pub fn e_j(&self) -> f64 {
        self.core.e_j
    }

    #[getter]
    pub fn e_k(&self) -> f64 {
        self.core.e_k
    }

    #[getter]
    pub fn e_xc_tot(&self) -> f64 {
        self.core.e_xc_tot
    }

    #[getter]
    pub fn e_xc_sigma(&self) -> f64 {
        self.core.e_xc_sigma
    }

    #[getter]
    pub fn npi(&self) -> usize {
        self.core.npi
    }

    #[getter]
    pub fn npi_elec(&self) -> f64 {
        self.core.npi_elec
    }

    #[getter]
    pub fn npi_elec_a(&self) -> f64 {
        self.core.npi_elec_a
    }

    #[getter]
    pub fn npi_elec_b(&self) -> f64 {
        self.core.npi_elec_b
    }

    #[getter]
    pub fn is_open(&self) -> bool {
        self.core.is_open
    }

    #[getter]
    pub fn occs_a(&self) -> Vec<f64> {
        self.core.occs_a.clone()
    }

    #[getter]
    pub fn occs_b(&self) -> Vec<f64> {
        self.core.occs_b.clone()
    }

    #[getter]
    pub fn obt_engs_a(&self) -> Vec<f64> {
        self.core.obt_engs_a.clone()
    }

    #[getter]
    pub fn obt_engs_b(&self) -> Vec<f64> {
        self.core.obt_engs_b.clone()
    }

    #[getter]
    pub fn cmat_a(&self, py: Python) -> Py<PyArray2<f64>> {
        self.core.cmat_a.clone().into_pyarray(py).unbind()
    }

    #[getter]
    pub fn cmat_b(&self, py: Python) -> Py<PyArray2<f64>> {
        self.core.cmat_b.clone().into_pyarray(py).unbind()
    }

    #[getter]
    pub fn dmat_a(&self, py: Python) -> Py<PyArray2<f64>> {
        self.core.dmat_a.clone().into_pyarray(py).unbind()
    }

    #[getter]
    pub fn dmat_b(&self, py: Python) -> Py<PyArray2<f64>> {
        self.core.dmat_b.clone().into_pyarray(py).unbind()
    }

    #[getter]
    pub fn dmat_tot(&self, py: Python) -> Py<PyArray2<f64>> {
        self.core.dmat_tot.clone().into_pyarray(py).unbind()
    }

    #[getter]
    pub fn pi_atos(&self) -> Vec<usize> {
        self.core.pi_atos.clone()
    }

    /// π-SCF 耗时（秒）
    #[getter]
    pub fn time_scf(&self) -> f64 {
        self.core.time_scf.as_secs_f64()
    }
}

/// 离域能计算结果
#[pyclass]
pub struct PiDelocResult {
    e_pi_mocv: f64,
    e_pi_mo: f64,
    e_pi_ao: f64,
    e_deloc: f64,
    npi: usize,
    npi_elec: f64,
    npi_elec_a: f64,
    npi_elec_b: f64,
    is_open: bool,
    pi_atos: Vec<usize>,
    mo: Arc<rswfn_api::qmcal::pi_ks::PiKsResult>,
    ao: Arc<rswfn_api::qmcal::pi_ks::PiKsResult>,
}

impl PiDelocResult {
    fn from_core(core: rswfn_api::qmcal::pi_ks::PiDelocResult) -> Self {
        let e_pi_mocv = core.e_pi_mocv;
        let e_pi_mo = core.e_pi_mo;
        let e_pi_ao = core.e_pi_ao;
        let e_deloc = core.e_deloc;
        let npi = core.npi;
        let npi_elec = core.npi_elec;
        let npi_elec_a = core.npi_elec_a;
        let npi_elec_b = core.npi_elec_b;
        let is_open = core.is_open;
        let pi_atos = core.pi_atos;
        let mo = Arc::new(core.mo);
        let ao = Arc::new(core.ao);
        Self {
            e_pi_mocv,
            e_pi_mo,
            e_pi_ao,
            e_deloc,
            npi,
            npi_elec,
            npi_elec_a,
            npi_elec_b,
            is_open,
            pi_atos,
            mo,
            ao,
        }
    }
}

#[pymethods]
impl PiDelocResult {
    #[getter]
    pub fn e_pi_mocv(&self) -> f64 {
        self.e_pi_mocv
    }

    #[getter]
    pub fn e_pi_mo(&self) -> f64 {
        self.e_pi_mo
    }

    #[getter]
    pub fn e_pi_ao(&self) -> f64 {
        self.e_pi_ao
    }

    #[getter]
    pub fn e_deloc(&self) -> f64 {
        self.e_deloc
    }

    #[getter]
    pub fn npi(&self) -> usize {
        self.npi
    }

    #[getter]
    pub fn npi_elec(&self) -> f64 {
        self.npi_elec
    }

    #[getter]
    pub fn npi_elec_a(&self) -> f64 {
        self.npi_elec_a
    }

    #[getter]
    pub fn npi_elec_b(&self) -> f64 {
        self.npi_elec_b
    }

    #[getter]
    pub fn is_open(&self) -> bool {
        self.is_open
    }

    #[getter]
    pub fn pi_atos(&self) -> Vec<usize> {
        self.pi_atos.clone()
    }

    /// 按相互作用开关得到的 π-SCF 结果
    #[getter]
    pub fn mo(&self) -> PiKsResult {
        PiKsResult { core: self.mo.clone() }
    }

    /// 全定域参考态的 π-SCF 结果
    #[getter]
    pub fn ao(&self) -> PiKsResult {
        PiKsResult { core: self.ao.clone() }
    }
}

/// 多块约束计算结果
#[pyclass]
pub struct PiBlocksResult {
    e_pi_mocv: f64,
    e_pi_mo: f64,
    e_pi_ao: f64,
    e_blocks: f64,
    e_blocks_minus_mo: f64,
    e_blocks_minus_ao: f64,
    npi: usize,
    npi_elec: f64,
    npi_elec_a: f64,
    npi_elec_b: f64,
    is_open: bool,
    pi_atos: Vec<usize>,
    mo: Arc<rswfn_api::qmcal::pi_ks::PiKsResult>,
    ao: Arc<rswfn_api::qmcal::pi_ks::PiKsResult>,
    blocks: Arc<rswfn_api::qmcal::pi_ks::PiKsResult>,
}

impl PiBlocksResult {
    fn from_core(core: rswfn_api::qmcal::pi_ks::PiBlocksResult) -> Self {
        let e_pi_mocv = core.e_pi_mocv;
        let e_pi_mo = core.e_pi_mo;
        let e_pi_ao = core.e_pi_ao;
        let e_blocks = core.e_blocks;
        let e_blocks_minus_mo = core.e_blocks_minus_mo;
        let e_blocks_minus_ao = core.e_blocks_minus_ao;
        let npi = core.npi;
        let npi_elec = core.npi_elec;
        let npi_elec_a = core.npi_elec_a;
        let npi_elec_b = core.npi_elec_b;
        let is_open = core.is_open;
        let pi_atos = core.pi_atos;
        let mo = Arc::new(core.mo);
        let ao = Arc::new(core.ao);
        let blocks = Arc::new(core.blocks);
        Self {
            e_pi_mocv,
            e_pi_mo,
            e_pi_ao,
            e_blocks,
            e_blocks_minus_mo,
            e_blocks_minus_ao,
            npi,
            npi_elec,
            npi_elec_a,
            npi_elec_b,
            is_open,
            pi_atos,
            mo,
            ao,
            blocks,
        }
    }
}

#[pymethods]
impl PiBlocksResult {
    #[getter]
    pub fn e_pi_mocv(&self) -> f64 {
        self.e_pi_mocv
    }

    #[getter]
    pub fn e_pi_mo(&self) -> f64 {
        self.e_pi_mo
    }

    #[getter]
    pub fn e_pi_ao(&self) -> f64 {
        self.e_pi_ao
    }

    #[getter]
    pub fn e_blocks(&self) -> f64 {
        self.e_blocks
    }

    #[getter]
    pub fn e_blocks_minus_mo(&self) -> f64 {
        self.e_blocks_minus_mo
    }

    #[getter]
    pub fn e_blocks_minus_ao(&self) -> f64 {
        self.e_blocks_minus_ao
    }

    #[getter]
    pub fn npi(&self) -> usize {
        self.npi
    }

    #[getter]
    pub fn npi_elec(&self) -> f64 {
        self.npi_elec
    }

    #[getter]
    pub fn npi_elec_a(&self) -> f64 {
        self.npi_elec_a
    }

    #[getter]
    pub fn npi_elec_b(&self) -> f64 {
        self.npi_elec_b
    }

    #[getter]
    pub fn is_open(&self) -> bool {
        self.is_open
    }

    #[getter]
    pub fn pi_atos(&self) -> Vec<usize> {
        self.pi_atos.clone()
    }

    #[getter]
    pub fn mo(&self) -> PiKsResult {
        PiKsResult { core: self.mo.clone() }
    }

    #[getter]
    pub fn ao(&self) -> PiKsResult {
        PiKsResult { core: self.ao.clone() }
    }

    #[getter]
    pub fn blocks(&self) -> PiKsResult {
        PiKsResult { core: self.blocks.clone() }
    }
}

/// 冻结 σ 背景下的 π-Kohn-Sham 计算器
#[pyclass]
pub struct PiKs {
    pub mole: Mole,
    pub func: CoreXcFunc,
    pub nrad: usize,
    pub lsph: usize,
    pub max_iter: usize,
    pub tol: f64,
    pub screen: f64,
    pub max_mem: usize,
}

impl PiKs {
    fn caler(&self) -> rswfn_api::qmcal::pi_ks::PiKs<'_> {
        let mut caler = rswfn_api::qmcal::pi_ks::PiKs::with_grid(
            &self.mole.core,
            self.nrad,
            self.lsph,
            self.func,
        );
        caler.max_iter = self.max_iter;
        caler.tol = self.tol;
        caler.screen = self.screen;
        caler.max_mem = self.max_mem;
        caler
    }
}

#[pymethods]
impl PiKs {
    /// 用默认格点（100 × 74）与显式泛函创建计算器
    #[new]
    pub fn new(mole: Mole, func: PyRef<'_, PyXcFunc>) -> Self {
        let core = func.to_core();
        Self {
            mole,
            func: core,
            nrad: 100,
            lsph: 74,
            max_iter: 200,
            tol: 1.0e-8,
            screen: 1.0e-11,
            max_mem: 8 * 1024 * 1024 * 1024,
        }
    }

    /// 用指定格点创建计算器
    #[staticmethod]
    pub fn with_grid(
        mole: Mole,
        nrad: usize,
        lsph: usize,
        func: PyRef<'_, PyXcFunc>,
    ) -> Self {
        let core = func.to_core();
        Self {
            mole,
            func: core,
            nrad,
            lsph,
            max_iter: 200,
            tol: 1.0e-8,
            screen: 1.0e-11,
            max_mem: 8 * 1024 * 1024 * 1024,
        }
    }

    /// 计算离域能与定域参考态
    pub fn run(&self) -> PyResult<PiDelocResult> {
        self.caler()
            .run()
            .map(PiDelocResult::from_core)
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 按原子的相互作用开关计算“离域/指定状态”与“全定域参考态”
    pub fn run_interact(&self, interact: Vec<bool>) -> PyResult<PiDelocResult> {
        self.caler()
            .run_interact(&interact)
            .map(PiDelocResult::from_core)
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 多块约束计算
    pub fn run_blocks(&self, blocks: Vec<PyRef<'_, PiBlock>>) -> PyResult<PiBlocksResult> {
        let blocks = blocks.iter().map(|b| b.core.clone()).collect();
        self.caler()
            .run_blocks(blocks)
            .map(PiBlocksResult::from_core)
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 只跑一种约束下的嵌入 π-SCF
    pub fn run_constraint(&self, constraint: PyRef<'_, PiConstraint>) -> PyResult<PiKsResult> {
        self.caler()
            .run_constraint(constraint.core.clone())
            .map(PiKsResult::new)
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 分子对象
    #[getter]
    pub fn mole(&self) -> Mole {
        self.mole.clone()
    }

    /// 交换相关泛函
    #[getter]
    pub fn func(&self) -> PyXcFunc {
        PyXcFunc::from_core(self.func)
    }
    #[setter(func)]
    pub fn set_func_value(&mut self, value: PyRef<'_, PyXcFunc>) {
        self.func = value.to_core();
    }

    /// 径向格点数
    #[getter]
    pub fn nrad(&self) -> usize {
        self.nrad
    }
    #[setter]
    pub fn set_nrad(&mut self, value: usize) {
        self.nrad = value;
    }

    /// 球面格点等级
    #[getter]
    pub fn lsph(&self) -> usize {
        self.lsph
    }
    #[setter]
    pub fn set_lsph(&mut self, value: usize) {
        self.lsph = value;
    }

    /// 最大 SCF 迭代次数
    #[getter]
    pub fn max_iter(&self) -> usize {
        self.max_iter
    }
    #[setter]
    pub fn set_max_iter(&mut self, value: usize) {
        self.max_iter = value;
    }

    /// 收敛阈值
    #[getter]
    pub fn tol(&self) -> f64 {
        self.tol
    }
    #[setter]
    pub fn set_tol(&mut self, value: f64) {
        self.tol = value;
    }

    /// Schwarz 筛选阈值
    #[getter]
    pub fn screen(&self) -> f64 {
        self.screen
    }
    #[setter]
    pub fn set_screen(&mut self, value: f64) {
        self.screen = value;
    }

    /// 内存上限（字节）
    #[getter]
    pub fn max_mem(&self) -> usize {
        self.max_mem
    }
    #[setter]
    pub fn set_max_mem(&mut self, value: usize) {
        self.max_mem = value;
    }
}

pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "pi_ks")?;
    m.add_class::<PiBlock>()?;
    m.add_class::<PiBlocksResult>()?;
    m.add_class::<PiConstraint>()?;
    m.add_class::<PiDelocResult>()?;
    m.add_class::<PiKs>()?;
    m.add_class::<PiKsResult>()?;
    parent_module.add_submodule(&m)
}
