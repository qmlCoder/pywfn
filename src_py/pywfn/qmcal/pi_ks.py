"""
冻结 σ 背景下的 π-Kohn-Sham 计算

对应 rswfn 的 `qmcal::pi_ks` 模块，提供按原子/原子块约束的嵌入 π-SCF，
用于计算 π 电子离域能以及多块约束下的能量分解。
"""

import numpy as np
from numpy.typing import NDArray

from pywfn import _core
from pywfn.base.mole import Mole


class PiBlock:
    """π 电子块：块内原子共享离域子空间

    Args:
        atoms: 块内原子索引（0 基）
    """

    def __init__(self, atoms: list[int]) -> None:
        self.core = _core.qmcal.pi_ks.PiBlock(atoms)  # type: ignore

    @staticmethod
    def with_electrons(atoms: list[int], electrons: float) -> "PiBlock":
        """用原子列表与显式总电子数创建块

        Args:
            atoms: 块内原子索引
            electrons: 显式块电子数（α+β 总数）

        Returns:
            PiBlock: π 电子块
        """
        obj = PiBlock.__new__(PiBlock)
        obj.core = _core.qmcal.pi_ks.PiBlock.with_electrons(atoms, electrons)  # type: ignore
        return obj

    @property
    def atoms(self) -> list[int]:
        """块内原子索引"""
        return self.core.atoms

    @property
    def electrons(self) -> float | None:
        """显式块电子数；None 表示由 MOCV π 布居决定"""
        return self.core.electrons


class PiConstraint:
    """π 电子自洽场的约束方式

    直接使用类属性 `PiConstraint.Free` / `PiConstraint.Atomic`，或通过
    `PiConstraint.Selective` / `PiConstraint.Blocks` / `PiConstraint.from_interact`
    创建带参数的约束。
    """

    def __init__(self, core: "_core.qmcal.pi_ks.PiConstraint") -> None:  # type: ignore
        self.core = core

    @staticmethod
    def Selective(interact: list[bool]) -> "PiConstraint":
        """按原子指定是否允许离域

        Args:
            interact: 每个原子的相互作用开关；长度应等于分子原子数

        Returns:
            PiConstraint: π 电子约束
        """
        return PiConstraint(_core.qmcal.pi_ks.PiConstraint.Selective(interact))  # type: ignore

    @staticmethod
    def Blocks(blocks: list[PiBlock]) -> "PiConstraint":
        """多块约束

        Args:
            blocks: π 电子块列表

        Returns:
            PiConstraint: π 电子约束
        """
        return PiConstraint(
            _core.qmcal.pi_ks.PiConstraint.Blocks([block.core for block in blocks])  # type: ignore
        )

    @staticmethod
    def from_interact(interact: list[bool]) -> "PiConstraint":
        """由逐原子的“是否与其他原子相互作用”开关构造约束

        Args:
            interact: 每个原子的相互作用开关

        Returns:
            PiConstraint: π 电子约束
        """
        return PiConstraint(_core.qmcal.pi_ks.PiConstraint.from_interact(interact))  # type: ignore

    def __repr__(self) -> str:
        return self.core.__repr__()


PiConstraint.Free = PiConstraint(_core.qmcal.pi_ks.PiConstraint.Free)  # type: ignore[attr-defined]
PiConstraint.Atomic = PiConstraint(_core.qmcal.pi_ks.PiConstraint.Atomic)  # type: ignore[attr-defined]


class PiKsResult:
    """单次约束 π-SCF 的结果

    Args:
        core: 底层 `_core.qmcal.pi_ks.PiKsResult` 对象
    """

    def __init__(self, core: "_core.qmcal.pi_ks.PiKsResult") -> None:  # type: ignore
        self.core = core

    @property
    def constraint(self) -> PiConstraint:
        """约束方式"""
        return PiConstraint(self.core.constraint)

    @property
    def converged(self) -> bool:
        """是否自洽收敛"""
        return self.core.converged

    @property
    def niter(self) -> int:
        """实际迭代次数"""
        return self.core.niter

    @property
    def delta_eng(self) -> float:
        """最后一次迭代的能量变化（Hartree）"""
        return self.core.delta_eng

    @property
    def e_emb(self) -> float:
        """嵌入能（Hartree）"""
        return self.core.e_emb

    @property
    def e_core(self) -> float:
        """核心能（Hartree）"""
        return self.core.e_core

    @property
    def e_j(self) -> float:
        """库仑能（Hartree）"""
        return self.core.e_j

    @property
    def e_k(self) -> float:
        """交换能（Hartree）"""
        return self.core.e_k

    @property
    def e_xc_tot(self) -> float:
        """总交换相关能（Hartree）"""
        return self.core.e_xc_tot

    @property
    def e_xc_sigma(self) -> float:
        """σ 骨架的交换相关能（Hartree）"""
        return self.core.e_xc_sigma

    @property
    def npi(self) -> int:
        """π 轨道数"""
        return self.core.npi

    @property
    def npi_elec(self) -> float:
        """π 电子总数"""
        return self.core.npi_elec

    @property
    def npi_elec_a(self) -> float:
        """α π 电子数"""
        return self.core.npi_elec_a

    @property
    def npi_elec_b(self) -> float:
        """β π 电子数"""
        return self.core.npi_elec_b

    @property
    def is_open(self) -> bool:
        """是否为开壳层体系"""
        return self.core.is_open

    @property
    def occs_a(self) -> list[float]:
        """α 轨道占据数"""
        return self.core.occs_a

    @property
    def occs_b(self) -> list[float]:
        """β 轨道占据数"""
        return self.core.occs_b

    @property
    def obt_engs_a(self) -> list[float]:
        """α 轨道能量"""
        return self.core.obt_engs_a

    @property
    def obt_engs_b(self) -> list[float]:
        """β 轨道能量"""
        return self.core.obt_engs_b

    @property
    def cmat_a(self) -> NDArray[np.float64]:
        """α π 轨道系数矩阵"""
        return self.core.cmat_a

    @property
    def cmat_b(self) -> NDArray[np.float64]:
        """β π 轨道系数矩阵"""
        return self.core.cmat_b

    @property
    def dmat_a(self) -> NDArray[np.float64]:
        """α π 密度矩阵"""
        return self.core.dmat_a

    @property
    def dmat_b(self) -> NDArray[np.float64]:
        """β π 密度矩阵"""
        return self.core.dmat_b

    @property
    def dmat_tot(self) -> NDArray[np.float64]:
        """总 π 密度矩阵"""
        return self.core.dmat_tot

    @property
    def pi_atos(self) -> list[int]:
        """π 原子轨道索引"""
        return self.core.pi_atos

    @property
    def time_scf(self) -> float:
        """π-SCF 耗时（秒）"""
        return self.core.time_scf


class PiDelocResult:
    """离域能计算结果

    Args:
        core: 底层 `_core.qmcal.pi_ks.PiDelocResult` 对象
    """

    def __init__(self, core: "_core.qmcal.pi_ks.PiDelocResult") -> None:  # type: ignore
        self.core = core

    @property
    def e_pi_mocv(self) -> float:
        """MOCV π 布居对应的嵌入能（Hartree）"""
        return self.core.e_pi_mocv

    @property
    def e_pi_mo(self) -> float:
        """全离域态 `E(π_MO)`（Hartree）"""
        return self.core.e_pi_mo

    @property
    def e_pi_ao(self) -> float:
        """全定域参考态 `E(π_AO)`（Hartree）"""
        return self.core.e_pi_ao

    @property
    def e_deloc(self) -> float:
        """离域能 `e_pi_mo − e_pi_ao`（Hartree）"""
        return self.core.e_deloc

    @property
    def npi(self) -> int:
        """π 轨道数"""
        return self.core.npi

    @property
    def npi_elec(self) -> float:
        """π 电子总数"""
        return self.core.npi_elec

    @property
    def npi_elec_a(self) -> float:
        """α π 电子数"""
        return self.core.npi_elec_a

    @property
    def npi_elec_b(self) -> float:
        """β π 电子数"""
        return self.core.npi_elec_b

    @property
    def is_open(self) -> bool:
        """是否为开壳层体系"""
        return self.core.is_open

    @property
    def pi_atos(self) -> list[int]:
        """π 原子轨道索引"""
        return self.core.pi_atos

    @property
    def mo(self) -> PiKsResult:
        """按相互作用开关得到的 π-SCF 结果"""
        return PiKsResult(self.core.mo)

    @property
    def ao(self) -> PiKsResult:
        """全定域参考态的 π-SCF 结果"""
        return PiKsResult(self.core.ao)


class PiBlocksResult:
    """多块约束计算结果

    Args:
        core: 底层 `_core.qmcal.pi_ks.PiBlocksResult` 对象
    """

    def __init__(self, core: "_core.qmcal.pi_ks.PiBlocksResult") -> None:  # type: ignore
        self.core = core

    @property
    def e_pi_mocv(self) -> float:
        """MOCV π 布居对应的嵌入能（Hartree）"""
        return self.core.e_pi_mocv

    @property
    def e_pi_mo(self) -> float:
        """全离域参考 `E(π_MO)`（Hartree）"""
        return self.core.e_pi_mo

    @property
    def e_pi_ao(self) -> float:
        """全定域参考 `E(π_AO)`（Hartree）"""
        return self.core.e_pi_ao

    @property
    def e_blocks(self) -> float:
        """多块约束态 `E(blocks)`（Hartree）"""
        return self.core.e_blocks

    @property
    def e_blocks_minus_mo(self) -> float:
        """`E(blocks) − E(π_MO)`（Hartree）"""
        return self.core.e_blocks_minus_mo

    @property
    def e_blocks_minus_ao(self) -> float:
        """`E(blocks) − E(π_AO)`（Hartree）"""
        return self.core.e_blocks_minus_ao

    @property
    def npi(self) -> int:
        """π 轨道数"""
        return self.core.npi

    @property
    def npi_elec(self) -> float:
        """π 电子总数"""
        return self.core.npi_elec

    @property
    def npi_elec_a(self) -> float:
        """α π 电子数"""
        return self.core.npi_elec_a

    @property
    def npi_elec_b(self) -> float:
        """β π 电子数"""
        return self.core.npi_elec_b

    @property
    def is_open(self) -> bool:
        """是否为开壳层体系"""
        return self.core.is_open

    @property
    def pi_atos(self) -> list[int]:
        """π 原子轨道索引"""
        return self.core.pi_atos

    @property
    def mo(self) -> PiKsResult:
        """全离域参考结果"""
        return PiKsResult(self.core.mo)

    @property
    def ao(self) -> PiKsResult:
        """全定域参考结果"""
        return PiKsResult(self.core.ao)

    @property
    def blocks(self) -> PiKsResult:
        """多块约束态结果"""
        return PiKsResult(self.core.blocks)


class PiKs:
    """冻结 σ 背景下的 π-Kohn-Sham 计算器

    Args:
        mole: 分子对象，需包含基组与轨道系数
        func: 泛函对象或名称字符串
    """

    def __init__(self, mole: Mole, func: object) -> None:
        from pywfn.rsxcs import _resolve

        self.mole = mole
        self.core = _core.qmcal.pi_ks.PiKs(mole.core, _resolve(func))  # type: ignore

    @classmethod
    def with_grid(
        cls, mole: Mole, nrad: int, lsph: int, func: object
    ) -> "PiKs":
        """用指定格点创建计算器

        Args:
            mole: 分子对象
            nrad: 径向格点数
            lsph: 球面格点等级
            func: 泛函对象或名称字符串

        Returns:
            PiKs: π-Kohn-Sham 计算器
        """
        from pywfn.rsxcs import _resolve

        obj = cls.__new__(cls)
        obj.mole = mole
        obj.core = _core.qmcal.pi_ks.PiKs.with_grid(  # type: ignore
            mole.core, nrad, lsph, _resolve(func)
        )
        return obj

    def run(self) -> PiDelocResult:
        """计算离域能与定域参考态

        Returns:
            PiDelocResult: 离域能计算结果
        """
        return PiDelocResult(self.core.run())

    def run_interact(self, interact: list[bool]) -> PiDelocResult:
        """按原子的相互作用开关计算离域/指定状态与全定域参考态

        Args:
            interact: 每个原子的相互作用开关；长度应等于分子原子数

        Returns:
            PiDelocResult: 离域能计算结果
        """
        return PiDelocResult(self.core.run_interact(interact))

    def run_blocks(self, blocks: list[PiBlock]) -> PiBlocksResult:
        """多块约束计算

        Args:
            blocks: π 电子块列表

        Returns:
            PiBlocksResult: 多块约束计算结果
        """
        return PiBlocksResult(
            self.core.run_blocks([block.core for block in blocks])
        )

    def run_constraint(self, constraint: PiConstraint) -> PiKsResult:
        """只跑一种约束下的嵌入 π-SCF

        Args:
            constraint: π 电子约束

        Returns:
            PiKsResult: 单次约束 π-SCF 结果
        """
        return PiKsResult(self.core.run_constraint(constraint.core))

    @property
    def func(self):
        """交换相关泛函"""
        return self.core.func

    @func.setter
    def func(self, value: object) -> None:
        from pywfn.rsxcs import _resolve

        self.core.func = _resolve(value)

    @property
    def nrad(self) -> int:
        """径向格点数"""
        return self.core.nrad

    @nrad.setter
    def nrad(self, value: int) -> None:
        self.core.nrad = value

    @property
    def lsph(self) -> int:
        """球面格点等级"""
        return self.core.lsph

    @lsph.setter
    def lsph(self, value: int) -> None:
        self.core.lsph = value

    @property
    def max_iter(self) -> int:
        """最大 SCF 迭代次数"""
        return self.core.max_iter

    @max_iter.setter
    def max_iter(self, value: int) -> None:
        self.core.max_iter = value

    @property
    def tol(self) -> float:
        """收敛阈值"""
        return self.core.tol

    @tol.setter
    def tol(self, value: float) -> None:
        self.core.tol = value

    @property
    def screen(self) -> float:
        """Schwarz 筛选阈值"""
        return self.core.screen

    @screen.setter
    def screen(self, value: float) -> None:
        self.core.screen = value

    @property
    def max_mem(self) -> int:
        """内存上限（字节）"""
        return self.core.max_mem

    @max_mem.setter
    def max_mem(self, value: int) -> None:
        self.core.max_mem = value
