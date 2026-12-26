use crate::base::{Ato, Atoms, Basis, Coefs, Mole};
use crate::qmcal::guess::Guess;
use crate::rsxcs::XcFunc as PyXcFunc;
use ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods};
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use rswfn_api;
use rswfn_api::qmcal::guess::Guess as CoreGuess;
use rswfn_api::qmcal::ks::Spin as CoreSpin;
use rswfn_api::rsxcs::XcFunc as CoreXcFunc;

/// 把格点坐标列表转换为 `(ngrid, 3)` 的 NumPy 数组
pub(crate) fn grids2array(py: Python, grids: &[[f64; 3]]) -> Py<PyArray2<f64>> {
    let ngrid = grids.len();
    let flat: Vec<f64> = grids.iter().flat_map(|grid| grid.iter().copied()).collect();
    Array2::from_shape_vec((ngrid, 3), flat)
        .expect("格点坐标数组形状不匹配")
        .into_pyarray(py)
        .unbind()
}

/// 自旋类型：闭壳层（RKS）或自旋极化（UKS）
#[pyclass(eq, eq_int, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Spin {
    Rks,
    Uks,
}

impl Spin {
    fn to_core(&self) -> CoreSpin {
        match self {
            Spin::Rks => CoreSpin::Rks,
            Spin::Uks => CoreSpin::Uks,
        }
    }

    fn from_core(core: CoreSpin) -> Self {
        match core {
            CoreSpin::Rks => Spin::Rks,
            CoreSpin::Uks => Spin::Uks,
        }
    }
}

/// 闭壳层（RKS）密度计算结果
#[pyclass]
pub struct RksRho {
    core: rswfn_api::qmcal::ks::RksRho,
}

#[pymethods]
impl RksRho {
    /// 各格点电子密度
    #[getter]
    pub fn rho(&self) -> Vec<f64> {
        self.core.rho.clone()
    }

    /// 各格点密度梯度 `(ngrid, 3)`
    #[getter]
    pub fn grad(&self, py: Python) -> Py<PyArray2<f64>> {
        grids2array(py, &self.core.grad)
    }

    /// 各格点 |∇ρ|²
    #[getter]
    pub fn sigma(&self) -> Vec<f64> {
        self.core.sigma.clone()
    }

    /// 各格点动能密度 τ（仅 meta-GGA 计算，否则为空）
    #[getter]
    pub fn tau(&self) -> Vec<f64> {
        self.core.tau.clone()
    }
}

/// 自旋极化（UKS）密度计算结果
#[pyclass]
pub struct UksRho {
    core: rswfn_api::qmcal::ks::UksRho,
}

#[pymethods]
impl UksRho {
    /// α 电子密度
    #[getter]
    pub fn rho_a(&self) -> Vec<f64> {
        self.core.rho_a.clone()
    }

    /// β 电子密度
    #[getter]
    pub fn rho_b(&self) -> Vec<f64> {
        self.core.rho_b.clone()
    }

    /// α 密度梯度 `(ngrid, 3)`
    #[getter]
    pub fn grad_a(&self, py: Python) -> Py<PyArray2<f64>> {
        grids2array(py, &self.core.grad_a)
    }

    /// β 密度梯度 `(ngrid, 3)`
    #[getter]
    pub fn grad_b(&self, py: Python) -> Py<PyArray2<f64>> {
        grids2array(py, &self.core.grad_b)
    }

    /// α 密度梯度内积 `∇ρ_α · ∇ρ_α`
    #[getter]
    pub fn sigma_aa(&self) -> Vec<f64> {
        self.core.sigma_aa.clone()
    }

    /// β 密度梯度内积 `∇ρ_β · ∇ρ_β`
    #[getter]
    pub fn sigma_bb(&self) -> Vec<f64> {
        self.core.sigma_bb.clone()
    }

    /// α/β 密度梯度交叉内积 `∇ρ_α · ∇ρ_β`
    #[getter]
    pub fn sigma_ab(&self) -> Vec<f64> {
        self.core.sigma_ab.clone()
    }

    /// α 动能密度 τ_α（仅 meta-GGA 计算，否则为空）
    #[getter]
    pub fn tau_a(&self) -> Vec<f64> {
        self.core.tau_a.clone()
    }

    /// β 动能密度 τ_β（仅 meta-GGA 计算，否则为空）
    #[getter]
    pub fn tau_b(&self) -> Vec<f64> {
        self.core.tau_b.clone()
    }
}

/// KS-DFT 计算结果（RKS / UKS 共用）
#[pyclass]
pub struct DftRes {
    core: rswfn_api::qmcal::ks::DftRes,
}

#[pymethods]
impl DftRes {
    /// 电子能量（含交换相关能）
    #[getter]
    pub fn ele_eng(&self) -> f64 {
        self.core.ele_eng
    }

    /// 交换相关能
    #[getter]
    pub fn xc_eng(&self) -> f64 {
        self.core.xc_eng
    }

    /// 核-核排斥能
    #[getter]
    pub fn nuc_eng(&self) -> f64 {
        self.core.nuc_eng
    }

    /// 交换相关泛函
    #[getter]
    pub fn func(&self) -> PyXcFunc {
        PyXcFunc::from_core(self.core.func)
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

    /// 数值积分格点数量
    #[getter]
    pub fn ngrid(&self) -> usize {
        self.core.ngrid
    }

    /// 各阶段耗时（秒），依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造, 格点部分]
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

    /// 数值积分耗时（秒）
    #[getter]
    pub fn time_grid(&self) -> f64 {
        self.core.times[4].as_secs_f64()
    }

    /// ⟨S²⟩ 期望值；闭壳层为 0
    #[getter]
    pub fn spin_sq(&self) -> f64 {
        self.core.spin_sq
    }

    /// 分子总能量（电子能量 + 核排斥能）
    pub fn total_eng(&self) -> f64 {
        self.core.total_eng()
    }
}

/// 数值积分格点分块信息
#[pyclass]
#[derive(Clone)]
pub struct GridBlock {
    pub(crate) core: rswfn_api::qmcal::ks::GridBlock,
}

#[pymethods]
impl GridBlock {
    /// 创建一个格点分块
    #[new]
    pub fn new(p0: usize, p1: usize, atm: usize, rmin: f64, rmax: f64, eaos: Vec<usize>) -> Self {
        Self {
            core: rswfn_api::qmcal::ks::GridBlock {
                p0,
                p1,
                atm,
                rmin,
                rmax,
                eaos,
            },
        }
    }

    /// 分块起始格点索引
    #[getter]
    pub fn p0(&self) -> usize {
        self.core.p0
    }

    /// 分块结束格点索引
    #[getter]
    pub fn p1(&self) -> usize {
        self.core.p1
    }

    /// 该分块所属的原子索引
    #[getter]
    pub fn atm(&self) -> usize {
        self.core.atm
    }

    /// 分块内离原子核的最近距离
    #[getter]
    pub fn rmin(&self) -> f64 {
        self.core.rmin
    }

    /// 分块内离原子核的最远距离
    #[getter]
    pub fn rmax(&self) -> f64 {
        self.core.rmax
    }

    /// 块内值得计算的原子轨道下标列表
    #[getter]
    pub fn eaos(&self) -> Vec<usize> {
        self.core.eaos.clone()
    }

    /// 给定原子轨道数时建议的每块格点数
    #[staticmethod]
    pub fn batch_size(nato: usize) -> usize {
        rswfn_api::qmcal::ks::GridBlock::batch_size(nato)
    }
}

/// Kohn-Sham（DFT）计算器
///
/// 保存构造时生成的格点、原子轨道取值与分块信息，对应上游 `qmcal::ks::DFT`。
#[pyclass]
pub struct DFT {
    core: rswfn_api::qmcal::ks::DFT<'static>,
    _mole: Box<rswfn_api::base::Mole>,
}

impl DFT {
    fn from_core(
        mole: Mole,
        func: CoreXcFunc,
        nrad: usize,
        nsph: usize,
        prune: bool,
        guess: CoreGuess,
        spin: CoreSpin,
    ) -> Self {
        let boxed = Box::new(mole.core.clone());
        let core = rswfn_api::qmcal::ks::DFT::new(&*boxed, func, nrad, nsph, prune, guess, spin);
        // safety: `boxed` 归本结构体所有，堆地址在结构体移动时保持不变，
        // 且 `core` 只在 `self` 存活期间被使用，因此延长到 'static 是安全的。
        let core: rswfn_api::qmcal::ks::DFT<'static> = unsafe { std::mem::transmute(core) };
        Self { core, _mole: boxed }
    }
}

#[pymethods]
impl DFT {
    /// 创建 Kohn-Sham 计算器
    ///
    /// ## 参数
    /// - `mole`: 分子对象
    /// - `func`: 泛函对象
    /// - `nrad`: 径向格点数
    /// - `nsph`: 球面格点数
    /// - `prune`: 是否对格点做裁剪
    /// - `guess`: SCF 初猜方法
    /// - `spin`: 自旋类型
    #[new]
    pub fn new(
        mole: Mole,
        func: PyRef<'_, PyXcFunc>,
        nrad: usize,
        nsph: usize,
        prune: bool,
        guess: Guess,
        spin: Spin,
    ) -> Self {
        Self::from_core(
            mole,
            func.to_core(),
            nrad,
            nsph,
            prune,
            guess.to_core(),
            spin.to_core(),
        )
    }

    /// 创建闭壳层（RKS）Kohn-Sham 计算器
    #[staticmethod]
    pub fn new_rks(
        mole: Mole,
        func: PyRef<'_, PyXcFunc>,
        nrad: usize,
        nsph: usize,
        prune: bool,
        guess: Guess,
    ) -> Self {
        Self::from_core(
            mole,
            func.to_core(),
            nrad,
            nsph,
            prune,
            guess.to_core(),
            CoreSpin::Rks,
        )
    }

    /// 创建自旋极化（UKS）Kohn-Sham 计算器
    #[staticmethod]
    pub fn new_uks(
        mole: Mole,
        func: PyRef<'_, PyXcFunc>,
        nrad: usize,
        nsph: usize,
        prune: bool,
        guess: Guess,
    ) -> Self {
        Self::from_core(
            mole,
            func.to_core(),
            nrad,
            nsph,
            prune,
            guess.to_core(),
            CoreSpin::Uks,
        )
    }

    /// 显著 AO 路径的统计信息：`(块数, 平均每块 AO 数, 最大每块 AO 数)`
    pub fn eao_stats(&self) -> (usize, f64, usize) {
        self.core.eao_stats()
    }

    /// 计算所有格点处的电子密度、密度梯度与 `|∇ρ|²`
    pub fn calc_rho(&self, dmat: Bound<'_, PyArray2<f64>>) -> RksRho {
        let dmat = dmat.readonly().as_array().to_owned();
        RksRho {
            core: self.core.calc_rho(&dmat),
        }
    }

    /// 由格点上的交换相关势构造交换相关矩阵
    pub fn calc_xcmat(
        &self,
        py: Python,
        vrhos: Vec<f64>,
        vsigmas: Vec<f64>,
        vtaus: Vec<f64>,
        rho1s: Vec<[f64; 3]>,
    ) -> Py<PyArray2<f64>> {
        self.core
            .calc_xcmat(&vrhos, &vsigmas, &vtaus, &rho1s)
            .into_pyarray(py)
            .unbind()
    }

    /// 给定密度矩阵，返回格点上积分得到的电子数
    pub fn grid_ele(&self, dmat: Bound<'_, PyArray2<f64>>) -> f64 {
        let dmat = dmat.readonly().as_array().to_owned();
        self.core.grid_ele(&dmat)
    }

    /// 执行 KS-DFT 自洽场计算
    pub fn run(&self) -> DftRes {
        DftRes {
            core: self.core.run(),
        }
    }

    /// 计算所有格点处的 α/β 密度、梯度与梯度内积
    pub fn calc_rho_spin(
        &self,
        dmat_a: Bound<'_, PyArray2<f64>>,
        dmat_b: Bound<'_, PyArray2<f64>>,
    ) -> UksRho {
        let dmat_a = dmat_a.readonly().as_array().to_owned();
        let dmat_b = dmat_b.readonly().as_array().to_owned();
        UksRho {
            core: self.core.calc_rho_spin(&dmat_a, &dmat_b),
        }
    }

    /// 计算 `⟨S²⟩ = s_z(s_z+1) + n_β − Tr(D_α S D_β S)`
    pub fn spin_sq(
        &self,
        dmat_a: Bound<'_, PyArray2<f64>>,
        dmat_b: Bound<'_, PyArray2<f64>>,
        smat: Bound<'_, PyArray2<f64>>,
    ) -> f64 {
        let dmat_a = dmat_a.readonly().as_array().to_owned();
        let dmat_b = dmat_b.readonly().as_array().to_owned();
        let smat = smat.readonly().as_array().to_owned();
        self.core.spin_sq(&dmat_a, &dmat_b, &smat)
    }

    /// 分子对象
    #[getter]
    pub fn mole(&self) -> Mole {
        Mole {
            core: (*self._mole).clone(),
        }
    }

    /// 交换相关泛函
    #[getter]
    pub fn func(&self) -> PyXcFunc {
        PyXcFunc::from_core(self.core.func)
    }
    #[setter(func)]
    pub fn set_func_value(&mut self, value: PyRef<'_, PyXcFunc>) {
        self.core.func = value.to_core();
    }

    /// 径向格点数
    #[getter]
    pub fn nrad(&self) -> usize {
        self.core.nrad
    }

    /// 球面格点数
    #[getter]
    pub fn nsph(&self) -> usize {
        self.core.nsph
    }

    /// 最大 SCF 迭代次数
    #[getter]
    pub fn max_iter(&self) -> usize {
        self.core.max_iter
    }
    #[setter]
    pub fn set_max_iter(&mut self, value: usize) {
        self.core.max_iter = value;
    }

    /// SCF 收敛阈值
    #[getter]
    pub fn tol(&self) -> f64 {
        self.core.tol
    }
    #[setter]
    pub fn set_tol(&mut self, value: f64) {
        self.core.tol = value;
    }

    /// 数值积分格点坐标 `(ngrid, 3)`
    #[getter]
    pub fn grids(&self, py: Python) -> Py<PyArray2<f64>> {
        grids2array(py, &self.core.grids)
    }

    /// 数值积分格点权重
    #[getter]
    pub fn weits(&self, py: Python) -> Py<PyArray1<f64>> {
        self.core.weits.clone().into_pyarray(py).unbind()
    }

    /// 数值积分格点数量
    #[getter]
    pub fn ngrid(&self) -> usize {
        self.core.ngrid
    }

    /// 原子轨道数量
    #[getter]
    pub fn nato(&self) -> usize {
        self.core.nato
    }

    /// 原子轨道在格点上的取值（展平）
    #[getter]
    pub fn chi0(&self, py: Python) -> Py<PyArray1<f64>> {
        self.core.chi0.clone().into_pyarray(py).unbind()
    }

    /// 原子轨道在格点上的梯度分量（展平）
    #[getter]
    pub fn chi1(&self, py: Python) -> Py<PyArray1<f64>> {
        self.core.chi1.clone().into_pyarray(py).unbind()
    }

    /// 双电子积分 screening 阈值
    #[getter]
    pub fn screen(&self) -> f64 {
        self.core.screen
    }
    #[setter]
    pub fn set_screen(&mut self, value: f64) {
        self.core.screen = value;
    }

    /// 内存上限（字节）
    #[getter]
    pub fn max_mem(&self) -> usize {
        self.core.max_mem
    }
    #[setter]
    pub fn set_max_mem(&mut self, value: usize) {
        self.core.max_mem = value;
    }

    /// 各原子间距
    #[getter]
    pub fn atm_dist(&self) -> Vec<f64> {
        self.core.atm_dist.clone()
    }

    /// 每个原子轨道所属的原子索引
    #[getter]
    pub fn ato_atms(&self) -> Vec<usize> {
        self.core.ato_atms.clone()
    }

    /// 每个原子轨道的有效半径
    #[getter]
    pub fn ato_rads(&self) -> Vec<f64> {
        self.core.ato_rads.clone()
    }

    /// 每个原子拥有的原子轨道索引
    #[getter]
    pub fn atm_atos(&self) -> Vec<Vec<usize>> {
        self.core.atm_atos.clone()
    }

    /// 每个格点所属的原子索引
    #[getter]
    pub fn grid_atm(&self) -> Vec<usize> {
        self.core.grid_atm.clone()
    }

    /// 每个格点离所属原子的距离
    #[getter]
    pub fn grid_dis(&self) -> Vec<f64> {
        self.core.grid_dis.clone()
    }

    /// 格点分块信息
    #[getter]
    pub fn blocks(&self) -> Vec<GridBlock> {
        self.core
            .blocks
            .iter()
            .map(|core| GridBlock { core: core.clone() })
            .collect()
    }

    /// SCF 初猜方法
    #[getter]
    pub fn guess(&self) -> Guess {
        Guess::from_core(self.core.guess)
    }
    #[setter]
    pub fn set_guess(&mut self, value: Guess) {
        self.core.guess = value.to_core();
    }

    /// 自旋类型
    #[getter]
    pub fn spin(&self) -> Spin {
        Spin::from_core(self.core.spin)
    }
    #[setter]
    pub fn set_spin(&mut self, value: Spin) {
        self.core.spin = value.to_core();
    }
}

/// 计算单个笛卡尔原子轨道在某格点处的取值与一阶导数
#[pyfunction]
pub fn ato_wfn_car(
    atoms: PyRef<'_, Atoms>,
    ato: PyRef<'_, Ato>,
    grid: [f64; 3],
) -> (f64, [f64; 3]) {
    rswfn_api::qmcal::ks::ato_wfn_car(&atoms.core, &ato.core, &grid)
}

/// 计算某个格点处所有原子轨道（raw 形式）的取值与一阶导数
#[pyfunction]
pub fn ato_wfn_raw(mole: PyRef<'_, Mole>, grid: [f64; 3]) -> (Vec<f64>, Vec<f64>) {
    rswfn_api::qmcal::ks::ato_wfn_raw(&mole.core, &grid)
}

/// 计算闭壳层 Kohn-Sham 电子能量
#[pyfunction]
pub fn rks_ele_eng(
    dmat: Bound<'_, PyArray2<f64>>,
    hmat: Bound<'_, PyArray2<f64>>,
    jmat: Bound<'_, PyArray2<f64>>,
    kmat: Bound<'_, PyArray2<f64>>,
    exact_x: f64,
    xc_eng: f64,
) -> f64 {
    let dmat = dmat.readonly().as_array().to_owned();
    let hmat = hmat.readonly().as_array().to_owned();
    let jmat = jmat.readonly().as_array().to_owned();
    let kmat = kmat.readonly().as_array().to_owned();
    rswfn_api::qmcal::ks::rks_ele_eng(&dmat, &hmat, &jmat, &kmat, exact_x, xc_eng)
}

/// 使用已加权精确交换矩阵 `K_ex` 的闭壳层 KS 电子能量
///
/// 返回 `E = Tr(DH) + ½Tr(DJ) − ¼Tr(DK_ex) + E_xc`。
#[pyfunction]
pub fn rks_ele_eng_kex(
    dmat: Bound<'_, PyArray2<f64>>,
    hmat: Bound<'_, PyArray2<f64>>,
    jmat: Bound<'_, PyArray2<f64>>,
    kex: Bound<'_, PyArray2<f64>>,
    xc_eng: f64,
) -> f64 {
    let dmat = dmat.readonly().as_array().to_owned();
    let hmat = hmat.readonly().as_array().to_owned();
    let jmat = jmat.readonly().as_array().to_owned();
    let kex = kex.readonly().as_array().to_owned();
    rswfn_api::qmcal::ks::rks_ele_eng_kex(&dmat, &hmat, &jmat, &kex, xc_eng)
}

/// 计算自旋极化 Kohn-Sham 电子能量
#[pyfunction]
pub fn uks_ele_eng(
    dmat: Bound<'_, PyArray2<f64>>,
    hmat: Bound<'_, PyArray2<f64>>,
    jmat: Bound<'_, PyArray2<f64>>,
    dmat_a: Bound<'_, PyArray2<f64>>,
    dmat_b: Bound<'_, PyArray2<f64>>,
    kmat_a: Bound<'_, PyArray2<f64>>,
    kmat_b: Bound<'_, PyArray2<f64>>,
    exact_x: f64,
    xc_eng: f64,
) -> f64 {
    let dmat = dmat.readonly().as_array().to_owned();
    let hmat = hmat.readonly().as_array().to_owned();
    let jmat = jmat.readonly().as_array().to_owned();
    let dmat_a = dmat_a.readonly().as_array().to_owned();
    let dmat_b = dmat_b.readonly().as_array().to_owned();
    let kmat_a = kmat_a.readonly().as_array().to_owned();
    let kmat_b = kmat_b.readonly().as_array().to_owned();
    rswfn_api::qmcal::ks::uks_ele_eng(
        &dmat, &hmat, &jmat, &dmat_a, &dmat_b, &kmat_a, &kmat_b, exact_x, xc_eng,
    )
}

/// 使用已加权精确交换矩阵 `K_ex,α/β` 的开壳层 KS 电子能量
///
/// 返回 `E = Tr(DH) + ½Tr(DJ) − ½[Tr(D_α K_ex,α) + Tr(D_β K_ex,β)] + E_xc`。
#[pyfunction]
pub fn uks_ele_eng_kex(
    dmat: Bound<'_, PyArray2<f64>>,
    hmat: Bound<'_, PyArray2<f64>>,
    jmat: Bound<'_, PyArray2<f64>>,
    dmat_a: Bound<'_, PyArray2<f64>>,
    dmat_b: Bound<'_, PyArray2<f64>>,
    kex_a: Bound<'_, PyArray2<f64>>,
    kex_b: Bound<'_, PyArray2<f64>>,
    xc_eng: f64,
) -> f64 {
    let dmat = dmat.readonly().as_array().to_owned();
    let hmat = hmat.readonly().as_array().to_owned();
    let jmat = jmat.readonly().as_array().to_owned();
    let dmat_a = dmat_a.readonly().as_array().to_owned();
    let dmat_b = dmat_b.readonly().as_array().to_owned();
    let kex_a = kex_a.readonly().as_array().to_owned();
    let kex_b = kex_b.readonly().as_array().to_owned();
    rswfn_api::qmcal::ks::uks_ele_eng_kex(
        &dmat, &hmat, &jmat, &dmat_a, &dmat_b, &kex_a, &kex_b, xc_eng,
    )
}

/// 由展平的原子轨道取值、梯度与密度矩阵计算闭壳层格点密度
#[pyfunction]
pub fn rks_rho_eao(
    chi0: Vec<f64>,
    chi1: Vec<f64>,
    ngrid: usize,
    nato: usize,
    dmat: Bound<'_, PyArray2<f64>>,
    blocks: Vec<PyRef<'_, GridBlock>>,
    with_tau: bool,
) -> RksRho {
    let dmat = dmat.readonly().as_array().to_owned();
    let blocks: Vec<rswfn_api::qmcal::ks::GridBlock> =
        blocks.iter().map(|b| b.core.clone()).collect();
    RksRho {
        core: rswfn_api::qmcal::ks::rks_rho_eao(
            &chi0, &chi1, ngrid, nato, &dmat, &blocks, with_tau,
        ),
    }
}

/// 计算闭壳层交换相关能
#[pyfunction]
pub fn rks_xc_eng(rho: PyRef<'_, RksRho>, zk: Vec<f64>, weits: Vec<f64>) -> f64 {
    rswfn_api::qmcal::ks::rks_xc_eng(&rho.core, &zk, &weits)
}

/// 由格点上的交换相关势构造闭壳层交换相关矩阵
#[pyfunction]
pub fn rks_xcmat_eao(
    py: Python,
    chi0: Vec<f64>,
    chi1: Vec<f64>,
    ngrid: usize,
    weits: Vec<f64>,
    vrhos: Vec<f64>,
    vsigmas: Vec<f64>,
    vtaus: Vec<f64>,
    rho1s: Vec<[f64; 3]>,
    blocks: Vec<PyRef<'_, GridBlock>>,
) -> Py<PyArray2<f64>> {
    let blocks: Vec<rswfn_api::qmcal::ks::GridBlock> =
        blocks.iter().map(|b| b.core.clone()).collect();
    rswfn_api::qmcal::ks::rks_xcmat_eao(
        &chi0, &chi1, ngrid, &weits, &vrhos, &vsigmas, &vtaus, &rho1s, &blocks,
    )
    .into_pyarray(py)
    .unbind()
}

/// 由展平的原子轨道取值、梯度与密度矩阵计算自旋极化格点密度
#[pyfunction]
pub fn uks_rho_eao(
    chi0: Vec<f64>,
    chi1: Vec<f64>,
    ngrid: usize,
    nato: usize,
    dmat_a: Bound<'_, PyArray2<f64>>,
    dmat_b: Bound<'_, PyArray2<f64>>,
    blocks: Vec<PyRef<'_, GridBlock>>,
    with_tau: bool,
) -> UksRho {
    let dmat_a = dmat_a.readonly().as_array().to_owned();
    let dmat_b = dmat_b.readonly().as_array().to_owned();
    let blocks: Vec<rswfn_api::qmcal::ks::GridBlock> =
        blocks.iter().map(|b| b.core.clone()).collect();
    UksRho {
        core: rswfn_api::qmcal::ks::uks_rho_eao(
            &chi0, &chi1, ngrid, nato, &dmat_a, &dmat_b, &blocks, with_tau,
        ),
    }
}

/// 计算自旋极化交换相关能
#[pyfunction]
pub fn uks_xc_eng(rho: PyRef<'_, UksRho>, zk: Vec<f64>, weits: Vec<f64>) -> f64 {
    rswfn_api::qmcal::ks::uks_xc_eng(&rho.core, &zk, &weits)
}

/// 由格点上的交换相关势构造自旋极化交换相关矩阵
#[pyfunction]
pub fn uks_xcmat_eao(
    py: Python,
    chi0: Vec<f64>,
    chi1: Vec<f64>,
    ngrid: usize,
    weits: Vec<f64>,
    blocks: Vec<PyRef<'_, GridBlock>>,
    rho: PyRef<'_, UksRho>,
    vr_a: Vec<f64>,
    vr_b: Vec<f64>,
    vs_aa: Vec<f64>,
    vs_bb: Vec<f64>,
    vs_ab: Vec<f64>,
    vt_a: Vec<f64>,
    vt_b: Vec<f64>,
) -> (Py<PyArray2<f64>>, Py<PyArray2<f64>>) {
    let blocks: Vec<rswfn_api::qmcal::ks::GridBlock> =
        blocks.iter().map(|b| b.core.clone()).collect();
    let (mat_a, mat_b) = rswfn_api::qmcal::ks::uks_xcmat_eao(
        &chi0, &chi1, ngrid, &weits, &blocks, &rho.core, &vr_a, &vr_b, &vs_aa, &vs_bb, &vs_ab,
        &vt_a, &vt_b,
    );
    (
        mat_a.into_pyarray(py).unbind(),
        mat_b.into_pyarray(py).unbind(),
    )
}

/// 在父模块中注册 `ks` 子模块。
pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "ks")?;
    m.add_class::<DFT>()?;
    m.add_class::<DftRes>()?;
    m.add_class::<GridBlock>()?;
    m.add_class::<RksRho>()?;
    m.add_class::<UksRho>()?;
    m.add_class::<Spin>()?;
    m.add("MAX_MEM", rswfn_api::qmcal::ks::MAX_MEM)?;
    m.add("MAX_SCF", rswfn_api::qmcal::ks::MAX_SCF)?;
    m.add("SCREEN", rswfn_api::qmcal::ks::SCREEN)?;
    m.add_function(wrap_pyfunction!(ato_wfn_car, &m)?)?;
    m.add_function(wrap_pyfunction!(ato_wfn_raw, &m)?)?;
    m.add_function(wrap_pyfunction!(rks_ele_eng, &m)?)?;
    m.add_function(wrap_pyfunction!(rks_ele_eng_kex, &m)?)?;
    m.add_function(wrap_pyfunction!(uks_ele_eng, &m)?)?;
    m.add_function(wrap_pyfunction!(uks_ele_eng_kex, &m)?)?;
    m.add_function(wrap_pyfunction!(rks_rho_eao, &m)?)?;
    m.add_function(wrap_pyfunction!(rks_xc_eng, &m)?)?;
    m.add_function(wrap_pyfunction!(rks_xcmat_eao, &m)?)?;
    m.add_function(wrap_pyfunction!(uks_rho_eao, &m)?)?;
    m.add_function(wrap_pyfunction!(uks_xc_eng, &m)?)?;
    m.add_function(wrap_pyfunction!(uks_xcmat_eao, &m)?)?;
    parent_module.add_submodule(&m)
}
