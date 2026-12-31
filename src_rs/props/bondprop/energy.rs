use crate::base::Mole;
use crate::rsxcs::XcFunc as PyXcFunc;
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use rswfn_api;
use rswfn_api::rsxcs::XcFunc as CoreXcFunc;

/// 原子对或一个通道对的五项相互作用能（Hartree，含符号）
#[pyclass]
#[derive(Clone, Copy)]
pub struct InteractionEnergy {
    core: rswfn_api::props::bondprop::energy::InteractionEnergy,
}

#[pymethods]
impl InteractionEnergy {
    /// 核间排斥
    #[getter]
    pub fn nuclear(&self) -> f64 {
        self.core.nuclear
    }
    /// A 的电子与 B 的核
    #[getter]
    pub fn electrons_a_nucleus_b(&self) -> f64 {
        self.core.electrons_a_nucleus_b
    }
    /// B 的电子与 A 的核
    #[getter]
    pub fn electrons_b_nucleus_a(&self) -> f64 {
        self.core.electrons_b_nucleus_a
    }
    /// 电子库仑交叉项
    #[getter]
    pub fn coulomb(&self) -> f64 {
        self.core.coulomb
    }
    /// 已乘以泛函精确交换比例的交换交叉项
    #[getter]
    pub fn exchange(&self) -> f64 {
        self.core.exchange
    }
    /// 静电部分（不含交换），Hartree
    pub fn electrostatic(&self) -> f64 {
        self.core.electrostatic()
    }
    /// 键相互作用能（含交换），负值表示稳定化，Hartree
    pub fn total(&self) -> f64 {
        self.core.total()
    }
}

/// Mulliken 键相互作用能的可加分解（通道按 σ、π、δ、φ 排列）
#[pyclass]
pub struct InteractionDecomposition {
    core: rswfn_api::props::bondprop::energy::InteractionDecomposition,
}

#[pymethods]
impl InteractionDecomposition {
    /// 不经通道投影独立计算的总量
    #[getter]
    pub fn energy(&self) -> InteractionEnergy {
        InteractionEnergy {
            core: self.core.energy,
        }
    }
    /// A 端各通道的 Mulliken 布居
    #[getter]
    pub fn population_a(&self) -> [f64; 4] {
        self.core.population_a
    }
    /// B 端各通道的 Mulliken 布居
    #[getter]
    pub fn population_b(&self) -> [f64; 4] {
        self.core.population_b
    }
    /// 行为 A 的通道、列为 B 的通道的相互作用能矩阵
    #[getter]
    pub fn matrix(&self) -> Vec<Vec<InteractionEnergy>> {
        self.core
            .matrix
            .iter()
            .map(|row| {
                row.iter()
                    .map(|&core| InteractionEnergy { core })
                    .collect()
            })
            .collect()
    }
    /// 各通道的总贡献（Hartree）
    pub fn components(&self) -> [f64; 4] {
        self.core.components()
    }
    /// 各通道中的精确交换贡献（Hartree）
    pub fn exchange_components(&self) -> [f64; 4] {
        self.core.exchange_components()
    }
    /// 各通道之和减去未投影的总量（Hartree）
    pub fn closure_error(&self) -> f64 {
        self.core.closure_error()
    }
}

/// 键能量计算器
#[pyclass]
pub struct Calculator {
    pub mole: Mole,
    pub func: Option<CoreXcFunc>,
}

impl Calculator {
    // 提取公共的 calculator 创建逻辑
    fn caler(&self) -> rswfn_api::props::bondprop::energy::Calculator<'_> {
        match self.func {
            Some(func) => rswfn_api::props::bondprop::energy::Calculator::with_func(&self.mole.core, func),
            None => rswfn_api::props::bondprop::energy::Calculator::new(&self.mole.core),
        }
    }
}

#[pymethods]
impl Calculator {
    /// 创建一个新的键能量计算器（泛函从来源文件读取）。
    #[new]
    pub fn new(mole: Mole) -> Self {
        Self { mole, func: None }
    }

    /// 用显式泛函创建键能量计算器。
    #[staticmethod]
    pub fn with_func(mole: Mole, func: PyRef<'_, PyXcFunc>) -> Self {
        Self {
            mole,
            func: Some(func.to_core()),
        }
    }

    /// 显式指定的泛函；`None` 表示从来源文件读取
    #[getter]
    pub fn func(&self) -> Option<PyXcFunc> {
        self.func.map(PyXcFunc::from_core)
    }

    /// 设置显式泛函
    #[setter(func)]
    pub fn set_func_value(&mut self, func: Option<PyRef<'_, PyXcFunc>>) {
        self.func = func.map(|value| value.to_core());
    }

    /// 键（两原子）对电子能量的可加贡献 `E_bond + E_cross`
    pub fn bond_energy(&self, atm1: usize, atm2: usize) -> PyResult<f64> {
        self.caler()
            .bond_energy(atm1, atm2)
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 键能按 σ / π / δ / φ 通道分解，返回四元组
    pub fn bond_energy_decom(
        &self,
        atm1: usize,
        atm2: usize,
    ) -> PyResult<(f64, f64, f64, f64)> {
        self.caler()
            .bond_energy_decom(atm1, atm2)
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 两原子间的 Mulliken 键相互作用能
    pub fn bond_interaction_energy(&self, a: usize, b: usize) -> PyResult<InteractionEnergy> {
        self.caler()
            .bond_interaction_energy(a, b)
            .map(|core| InteractionEnergy { core })
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 两原子间的 Mulliken 键相互作用能按通道分解
    pub fn bond_interaction_energy_decom(
        &self,
        a: usize,
        b: usize,
    ) -> PyResult<InteractionDecomposition> {
        self.caler()
            .bond_interaction_energy_decom(a, b)
            .map(|core| InteractionDecomposition { core })
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 两原子间的 Becke 键相互作用能
    pub fn bond_interaction_energy_becke(&self, a: usize, b: usize) -> PyResult<InteractionEnergy> {
        self.caler()
            .bond_interaction_energy_becke(a, b)
            .map(|core| InteractionEnergy { core })
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 在给定未裁剪 Becke 网格 (nrad, nsph) 下的键相互作用能
    pub fn bond_interaction_energy_becke_with_grid(
        &self,
        a: usize,
        b: usize,
        nrad: usize,
        nsph: usize,
    ) -> PyResult<InteractionEnergy> {
        self.caler()
            .bond_interaction_energy_becke_with_grid(a, b, nrad, nsph)
            .map(|core| InteractionEnergy { core })
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 两原子间的 Becke 键相互作用能按通道分解
    pub fn bond_interaction_energy_becke_decom(
        &self,
        a: usize,
        b: usize,
    ) -> PyResult<InteractionDecomposition> {
        self.caler()
            .bond_interaction_energy_becke_decom(a, b)
            .map(|core| InteractionDecomposition { core })
            .map_err(|e| PyRuntimeError::new_err(e))
    }

    /// 在给定未裁剪 Becke 网格 (nrad, nsph) 下的通道分解
    pub fn bond_interaction_energy_becke_decom_with_grid(
        &self,
        a: usize,
        b: usize,
        nrad: usize,
        nsph: usize,
    ) -> PyResult<InteractionDecomposition> {
        self.caler()
            .bond_interaction_energy_becke_decom_with_grid(a, b, nrad, nsph)
            .map(|core| InteractionDecomposition { core })
            .map_err(|e| PyRuntimeError::new_err(e))
    }
}

/// 在父模块中注册 `energy` 子模块。
pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "energy")?;
    m.add_class::<Calculator>()?;
    m.add_class::<InteractionEnergy>()?;
    m.add_class::<InteractionDecomposition>()?;
    let interaction = PyModule::new(parent_module.py(), "interaction")?;
    interaction.add_class::<InteractionEnergy>()?;
    interaction.add_class::<InteractionDecomposition>()?;
    m.add_submodule(&interaction)?;
    parent_module.add_submodule(&m)
}
