//! 交换相关泛函（XC）计算模块。
//!
//! 对应 `rswfn_api::rsxcs`，提供 DFT 计算中常用的泛函：B3LYP、PBE0、M06-L、
//! M06-2X、wB97XD，以及方法标签 `HF`；每个泛函在内部映射到一个或多个 libxc
//! 分量，由 `rsxcs` 后端求值。

use pyo3::prelude::*;
use rswfn_api;

/// 项目支持的 DFT 泛函（内部映射到 libxc 分量）
#[pyclass(eq)]
#[derive(Clone, Copy, PartialEq, Eq)]
pub struct XcFunc {
    core: rswfn_api::rsxcs::XcFunc,
}

impl XcFunc {
    /// 转换成 rswfn 对应的枚举值
    pub(crate) fn to_core(&self) -> rswfn_api::rsxcs::XcFunc {
        self.core
    }

    /// 由 rswfn 的枚举值构造
    pub(crate) fn from_core(core: rswfn_api::rsxcs::XcFunc) -> Self {
        Self { core }
    }
}

#[pymethods]
impl XcFunc {
    /// Hartree-Fock：没有任何 DFT 分量，精确交换系数为 1
    ///
    /// 它不是 DFT 泛函，不出现在 `supported` / `supported_names` 中，
    /// 只为那些「需要指出波函数用的是什么泛函」的路径提供统一表示。
    #[classattr]
    pub fn HF() -> Self {
        Self::from_core(rswfn_api::rsxcs::XcFunc::HF)
    }

    /// B3LYP（libxc `hyb_gga_xc_b3lyp`）
    #[classattr]
    pub fn B3LYP() -> Self {
        Self::from_core(rswfn_api::rsxcs::XcFunc::B3LYP)
    }

    /// PBE0（libxc `hyb_gga_xc_pbeh`）
    #[classattr]
    pub fn PBE0() -> Self {
        Self::from_core(rswfn_api::rsxcs::XcFunc::PBE0)
    }

    /// M06-L（`mgga_x_m06_l` + `mgga_c_m06_l`）
    #[classattr]
    pub fn M06L() -> Self {
        Self::from_core(rswfn_api::rsxcs::XcFunc::M06L)
    }

    /// M06-2X（`hyb_mgga_x_m06_2x` + `mgga_c_m06_2x`）
    #[classattr]
    pub fn M062X() -> Self {
        Self::from_core(rswfn_api::rsxcs::XcFunc::M062X)
    }

    /// wB97XD（libxc `hyb_gga_xc_wb97x_d`，range-separated 杂化）
    #[classattr]
    pub fn WB97XD() -> Self {
        Self::from_core(rswfn_api::rsxcs::XcFunc::WB97XD)
    }

    /// 从泛函名解析（忽略大小写、连字符与下划线）
    ///
    /// 支持常用名 `B3LYP`、`PBE0`（`pbeh`/`pbe1pbe`）、`M06-L`/`m06l`、
    /// `M06-2X`/`m062x`、`wB97XD`，以及方法标签 `hf`/`rhf`/`uhf`。
    /// 不接受 libxc / rsxcs 短名或其它组合写法。
    #[staticmethod]
    pub fn from_name(name: &str) -> Option<XcFunc> {
        rswfn_api::rsxcs::XcFunc::from_name(name).map(Self::from_core)
    }

    /// 规范名称（如 `B3LYP`、`M06-2X`、`wB97XD`；HF 为 `HF`）
    pub fn name(&self) -> String {
        self.core.name().to_string()
    }

    /// 精确（Hartree-Fock）交换系数
    ///
    /// 全局杂化泛函为混合系数 `cam_alpha`；range-separated 泛函返回长程精确
    /// 交换系数 `cam_alpha`（完整算符请用 `exchange_weights`）。
    pub fn exact_x(&self) -> f64 {
        self.core.exact_x()
    }

    /// 精确交换算符权重 `(w_full, w_lr)`
    ///
    /// 精确交换算符为 `w_full * (1/r12) + w_lr * erf(ω r12) / r12`（ω 为
    /// `cam_omega`）；全局杂化与纯泛函的 `w_lr == 0`。
    pub fn exchange_weights(&self) -> (f64, f64) {
        self.core.exchange_weights()
    }

    /// 若精确交换需要 range-separated（erf）积分，返回 `ω`（逆 Bohr）
    pub fn range_separation_omega(&self) -> Option<f64> {
        self.core.range_separation_omega()
    }

    /// libxc 的 `cam_alpha`（长程精确交换比例）
    pub fn cam_alpha(&self) -> f64 {
        self.core.cam_alpha()
    }

    /// libxc 的 `cam_beta`（短程精确交换附加比例）
    pub fn cam_beta(&self) -> f64 {
        self.core.cam_beta()
    }

    /// libxc 的 `cam_omega`（range-separation 参数，逆 Bohr）
    pub fn cam_omega(&self) -> f64 {
        self.core.cam_omega()
    }

    /// 是否为 range-separated 杂化泛函
    pub fn is_range_separated(&self) -> bool {
        self.core.is_range_separated()
    }

    /// 是否为 Hartree-Fock（没有交换相关项）
    pub fn is_hf(&self) -> bool {
        self.core.is_hf()
    }

    /// 是否为杂化泛函（含精确交换的 DFT 泛函）
    ///
    /// HF 的精确交换系数虽然为 1，但它没有 DFT 分量，不算杂化泛函。
    pub fn is_hybrid(&self) -> bool {
        self.core.is_hybrid()
    }

    /// 是否为 meta-GGA（求值需要动能密度 `τ`）
    pub fn needs_tau(&self) -> bool {
        self.core.needs_tau()
    }

    /// 泛函家族标签（如 `杂化 GGA`、`杂化 MGGA`、`range-separated 杂化 GGA`）
    pub fn family(&self) -> String {
        self.core.family().to_string()
    }

    /// 一行说明（用于命令行提示等）
    pub fn describe(&self) -> String {
        self.core.describe().to_string()
    }

    /// 返回泛函的字符串表示
    pub fn __repr__(&self) -> String {
        format!("XcFunc({})", self.core.name())
    }
}

/// 泛函说明（用于 `qmcal dft list-funcs` 等提示）
#[pyclass]
pub struct FuncInfo {
    core: rswfn_api::rsxcs::FuncInfo,
}

#[pymethods]
impl FuncInfo {
    /// 规范名称
    #[getter]
    pub fn name(&self) -> String {
        self.core.name.to_string()
    }

    /// 家族标签
    #[getter]
    pub fn family(&self) -> String {
        self.core.family.to_string()
    }

    /// 是否为杂化泛函
    #[getter]
    pub fn hybrid(&self) -> bool {
        self.core.hybrid
    }

    /// 是否为 meta-GGA（需要动能密度 τ）
    #[getter]
    pub fn needs_tau(&self) -> bool {
        self.core.needs_tau
    }

    /// 全局/长程精确交换系数 cam_alpha
    #[getter]
    pub fn exact_x(&self) -> f64 {
        self.core.exact_x
    }

    /// 长程精确交换比例
    #[getter]
    pub fn cam_alpha(&self) -> f64 {
        self.core.cam_alpha
    }

    /// 短程精确交换附加比例
    #[getter]
    pub fn cam_beta(&self) -> f64 {
        self.core.cam_beta
    }

    /// range-separation 参数
    #[getter]
    pub fn cam_omega(&self) -> f64 {
        self.core.cam_omega
    }

    /// 是否为 range-separated 杂化
    #[getter]
    pub fn range_separated(&self) -> bool {
        self.core.range_separated
    }

    /// 返回泛函说明的字符串表示
    pub fn __repr__(&self) -> String {
        format!(
            "FuncInfo(name={:?}, family={:?})",
            self.core.name, self.core.family
        )
    }
}

/// 泛函计算器
///
/// 由 `RsXcs.with_func` 指定具体泛函；`RsXcs()` 默认使用 B3LYP。
/// 泛函由外部 `rsxcs` 全部求值；精确交换算符的权重通过
/// `XcFunc.exchange_weights` 提供给 KS 模块。
#[pyclass]
pub struct RsXcs {
    pub core: rswfn_api::rsxcs::RsXcs,
}

#[pymethods]
impl RsXcs {
    /// 创建默认（B3LYP）泛函计算器
    ///
    /// ## 返回
    /// 返回一个 RsXcs 对象
    #[new]
    pub fn new() -> Self {
        Self {
            core: rswfn_api::rsxcs::RsXcs::new(),
        }
    }

    /// 创建指定泛函的计算器
    ///
    /// ## 参数
    /// - `func`: 泛函对象，如 `XcFunc.B3LYP`
    ///
    /// ## 返回
    /// 返回一个 RsXcs 对象
    #[staticmethod]
    pub fn with_func(func: PyRef<'_, XcFunc>) -> Self {
        Self {
            core: rswfn_api::rsxcs::RsXcs::with_func(func.to_core()),
        }
    }

    /// 当前使用的泛函
    ///
    /// ## 返回
    /// 返回 XcFunc 对象
    pub fn func(&self) -> XcFunc {
        XcFunc::from_core(self.core.func())
    }

    /// 当前泛函的精确交换系数
    ///
    /// ## 返回
    /// 返回 0 到 1 之间的比例系数
    pub fn exact_x(&self) -> f64 {
        self.core.exact_x()
    }

    /// 计算交换相关泛函的能量及其一阶导数
    ///
    /// ## 参数
    /// - `rho`: 各格点的电子密度列表
    /// - `sigma`: 各格点的密度梯度平方列表
    /// - `tau`: 动能密度 `τ = ½ Σ_i |∇ψ_i|²`（闭壳层与总密度同口径）；仅
    ///   meta-GGA 使用，其余泛函可传空列表
    ///
    /// ## 返回
    /// 返回 `(zk, vrho, vsigma, vtau)` 四元组，均为与输入等长的列表；
    /// `vtau` 在非 meta-GGA 时为空列表
    pub fn run(
        &self,
        rho: Vec<f64>,
        sigma: Vec<f64>,
        tau: Vec<f64>,
    ) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        self.core.run(&rho, &sigma, &tau)
    }

    /// 计算自旋极化交换相关泛函的能量及其一阶导数
    ///
    /// ## 参数
    /// - `rho_a`: 各格点的 α 电子密度列表
    /// - `rho_b`: 各格点的 β 电子密度列表
    /// - `saa`: 各格点的 sigma_aa 列表
    /// - `sbb`: 各格点的 sigma_bb 列表
    /// - `sab`: 各格点的 sigma_ab 列表
    /// - `tau_a`: α 动能密度 `τ_α`（仅 meta-GGA 使用，其余泛函可传空列表）
    /// - `tau_b`: β 动能密度 `τ_β`（仅 meta-GGA 使用，其余泛函可传空列表）
    ///
    /// ## 返回
    /// 返回 `(zk, vrho_a, vrho_b, vsigma_aa, vsigma_bb, vsigma_ab, vtau_a,
    /// vtau_b)` 八元组，均为与输入等长的列表；`vtau_a` / `vtau_b` 在非
    /// meta-GGA 时为空列表
    #[allow(clippy::too_many_arguments)]
    pub fn run_spin(
        &self,
        rho_a: Vec<f64>,
        rho_b: Vec<f64>,
        saa: Vec<f64>,
        sbb: Vec<f64>,
        sab: Vec<f64>,
        tau_a: Vec<f64>,
        tau_b: Vec<f64>,
    ) -> (
        Vec<f64>,
        Vec<f64>,
        Vec<f64>,
        Vec<f64>,
        Vec<f64>,
        Vec<f64>,
        Vec<f64>,
        Vec<f64>,
    ) {
        self.core
            .run_spin(&rho_a, &rho_b, &saa, &sbb, &sab, &tau_a, &tau_b)
    }

    /// 返回求值器的字符串表示
    pub fn __repr__(&self) -> String {
        format!("RsXcs({})", self.func().name())
    }
}

/// 支持的 DFT 泛函列表（不含 HF）
///
/// ## 返回
/// 返回 XcFunc 对象列表
#[pyfunction]
pub fn supported() -> Vec<XcFunc> {
    rswfn_api::rsxcs::supported()
        .into_iter()
        .map(XcFunc::from_core)
        .collect()
}

/// 支持的 DFT 泛函名称列表（顺序与 `supported` 一致）
///
/// ## 返回
/// 返回泛函名称列表
#[pyfunction]
pub fn supported_names() -> Vec<String> {
    rswfn_api::rsxcs::supported_names()
        .into_iter()
        .map(|name| name.to_string())
        .collect()
}

/// 所有支持泛函的元数据清单（顺序与 `supported` 一致）
///
/// ## 返回
/// 返回 FuncInfo 对象列表
#[pyfunction]
pub fn func_infos() -> Vec<FuncInfo> {
    rswfn_api::rsxcs::func_infos()
        .into_iter()
        .map(|core| FuncInfo { core })
        .collect()
}

pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "rsxcs")?;
    m.add_class::<XcFunc>()?;
    m.add_class::<FuncInfo>()?;
    m.add_class::<RsXcs>()?;
    m.add_function(wrap_pyfunction!(supported, &m)?)?;
    m.add_function(wrap_pyfunction!(supported_names, &m)?)?;
    m.add_function(wrap_pyfunction!(func_infos, &m)?)?;
    parent_module.add_submodule(&m)
}
