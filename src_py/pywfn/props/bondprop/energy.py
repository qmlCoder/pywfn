"""键能量与 Mulliken 键相互作用能"""

from pywfn import _core
from pywfn.base.mole import Mole


class InteractionEnergy:
    """原子对或一个通道对的五项相互作用能（Hartree，含符号）

    Args:
        core: 底层 `_core.props.bondprop.energy.InteractionEnergy` 对象
    """

    def __init__(self, core: "_core.props.bondprop.energy.InteractionEnergy") -> None:  # type: ignore
        self.core = core

    @property
    def nuclear(self) -> float:
        """核间排斥"""
        return self.core.nuclear

    @property
    def electrons_a_nucleus_b(self) -> float:
        """A 的电子与 B 的核"""
        return self.core.electrons_a_nucleus_b

    @property
    def electrons_b_nucleus_a(self) -> float:
        """B 的电子与 A 的核"""
        return self.core.electrons_b_nucleus_a

    @property
    def coulomb(self) -> float:
        """电子库仑交叉项"""
        return self.core.coulomb

    @property
    def exchange(self) -> float:
        """已乘以泛函精确交换比例的交换交叉项"""
        return self.core.exchange

    def electrostatic(self) -> float:
        """静电部分（不含交换），Hartree"""
        return self.core.electrostatic()

    def total(self) -> float:
        """键相互作用能（含交换），负值表示稳定化，Hartree"""
        return self.core.total()


class InteractionDecomposition:
    """Mulliken 键相互作用能的可加分解（通道按 σ、π、δ、φ 排列）

    Args:
        core: 底层 `_core.props.bondprop.energy.InteractionDecomposition` 对象
    """

    def __init__(self, core: "_core.props.bondprop.energy.InteractionDecomposition") -> None:  # type: ignore
        self.core = core

    @property
    def energy(self) -> InteractionEnergy:
        """不经通道投影独立计算的总量"""
        return InteractionEnergy(self.core.energy)

    @property
    def population_a(self) -> list[float]:
        """A 端各通道的 Mulliken 布居"""
        return self.core.population_a

    @property
    def population_b(self) -> list[float]:
        """B 端各通道的 Mulliken 布居"""
        return self.core.population_b

    @property
    def matrix(self) -> list[list[InteractionEnergy]]:
        """行为 A 的通道、列为 B 的通道的相互作用能矩阵"""
        return [[InteractionEnergy(item) for item in row] for row in self.core.matrix]

    def components(self) -> list[float]:
        """各通道的总贡献（Hartree）"""
        return self.core.components()

    def exchange_components(self) -> list[float]:
        """各通道中的精确交换贡献（Hartree）"""
        return self.core.exchange_components()

    def closure_error(self) -> float:
        """各通道之和减去未投影的总量（Hartree）"""
        return self.core.closure_error()


class Calculator:
    """键能量计算器

    把完整电子能量按“键 / 其余 / 交叉”做可加分解，并支持 Mulliken
    键相互作用能及其按 σ/π/δ/φ 通道的分解。仅支持由高斯 log/out 读入、
    或由 pywfn 计算结果重建、且为闭壳层、含轨道系数的分子。

    Args:
        mole: 分子对象
        func: 显式泛函（`XcFunc` 对象或名称字符串）；为 None 时从来源文件读取
    """

    def __init__(self, mole: Mole, func: object | None = None) -> None:
        from pywfn.rsxcs import _resolve

        self.mole = mole
        if func is None:
            self.core = _core.props.bondprop.energy.Calculator(mole.core)  # type: ignore
        else:
            self.core = _core.props.bondprop.energy.Calculator.with_func(  # type: ignore
                mole.core, _resolve(func)
            )

    @classmethod
    def with_func(cls, mole: Mole, func: object) -> "Calculator":
        """用显式泛函创建键能量计算器

        Args:
            mole: 分子对象
            func: 泛函对象（`XcFunc`）或名称字符串

        Returns:
            Calculator: 键能量计算器
        """
        return cls(mole, func)

    @property
    def func(self):
        """显式指定的泛函；None 表示从来源文件读取"""
        return self.core.func

    @func.setter
    def func(self, value: object | None) -> None:
        from pywfn.rsxcs import _resolve

        self.core.func = None if value is None else _resolve(value)

    def bond_energy(self, atm1: int, atm2: int) -> float:
        """键（两原子）对电子能量的可加贡献 ``E_bond + E_cross``"""
        return self.core.bond_energy(atm1, atm2)

    def bond_energy_decom(
        self, atm1: int, atm2: int
    ) -> tuple[float, float, float, float]:
        """键能按 σ / π / δ / φ 通道分解"""
        return self.core.bond_energy_decom(atm1, atm2)

    def bond_interaction_energy(self, a: int, b: int) -> InteractionEnergy:
        """两原子间的 Mulliken 键相互作用能

        Args:
            a: 第一个原子索引
            b: 第二个原子索引

        Returns:
            InteractionEnergy: 五项相互作用能
        """
        return InteractionEnergy(self.core.bond_interaction_energy(a, b))

    def bond_interaction_energy_decom(
        self, a: int, b: int
    ) -> InteractionDecomposition:
        """两原子间的 Mulliken 键相互作用能按通道分解

        Args:
            a: 第一个原子索引
            b: 第二个原子索引

        Returns:
            InteractionDecomposition: 通道分解结果
        """
        return InteractionDecomposition(
            self.core.bond_interaction_energy_decom(a, b)
        )

    def bond_interaction_energy_becke(self, a: int, b: int) -> InteractionEnergy:
        """两原子间的 Becke 加权占据空间投影键相互作用能（默认 110 × 1454 未裁剪网格）

        Args:
            a: 第一个原子索引
            b: 第二个原子索引

        Returns:
            InteractionEnergy: 五项相互作用能
        """
        return InteractionEnergy(self.core.bond_interaction_energy_becke(a, b))

    def bond_interaction_energy_becke_with_grid(
        self, a: int, b: int, nrad: int, nsph: int
    ) -> InteractionEnergy:
        """在给定未裁剪 Becke 网格下计算两原子间的 Becke 键相互作用能

        Args:
            a: 第一个原子索引
            b: 第二个原子索引
            nrad: 径向点数
            nsph: 球面点数

        Returns:
            InteractionEnergy: 五项相互作用能
        """
        return InteractionEnergy(
            self.core.bond_interaction_energy_becke_with_grid(a, b, nrad, nsph)
        )

    def bond_interaction_energy_becke_decom(
        self, a: int, b: int
    ) -> InteractionDecomposition:
        """两原子间的 Becke 键相互作用能按 σ/π/δ/φ 通道分解

        Args:
            a: 第一个原子索引
            b: 第二个原子索引

        Returns:
            InteractionDecomposition: 通道分解结果
        """
        return InteractionDecomposition(
            self.core.bond_interaction_energy_becke_decom(a, b)
        )

    def bond_interaction_energy_becke_decom_with_grid(
        self, a: int, b: int, nrad: int, nsph: int
    ) -> InteractionDecomposition:
        """在给定未裁剪 Becke 网格下按 σ/π/δ/φ 通道分解 Becke 键相互作用能

        Args:
            a: 第一个原子索引
            b: 第二个原子索引
            nrad: 径向点数
            nsph: 球面点数

        Returns:
            InteractionDecomposition: 通道分解结果
        """
        return InteractionDecomposition(
            self.core.bond_interaction_energy_becke_decom_with_grid(a, b, nrad, nsph)
        )
