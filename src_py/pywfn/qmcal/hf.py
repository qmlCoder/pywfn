"""
Hartree-Fock 计算

对应 rswfn 的 `qmcal::hf` 模块，提供闭壳层（RHF）与无限制（UHF）Hartree-Fock
自洽场计算，以及由密度矩阵与 Fock 矩阵计算电子能量的工具函数。
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from pywfn import _core
from pywfn.base import Basis, Coefs, Mole
from pywfn.qmcal.guess import Guess


@dataclass
class RhfRes:
    """闭壳层（限制性）Hartree-Fock（RHF）计算结果"""

    ele_eng: float
    """电子能量（Hartree）"""
    nuc_eng: float
    """核-核排斥能（Hartree）"""
    converged: bool
    """是否自洽收敛"""
    niter: int
    """实际迭代次数"""
    delta_eng: float
    """最后一次迭代的能量变化（Hartree）"""
    coefs: Coefs
    """分子轨道系数"""
    basis: Basis
    """基组信息"""
    form: str
    """实际使用的积分形式"""
    times: list[float]
    """各阶段耗时（秒），依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造]"""

    @property
    def time_int1e(self) -> float:
        """单电子积分耗时（秒）"""
        return self.times[0]

    @property
    def time_int2e(self) -> float:
        """双电子积分耗时（秒）"""
        return self.times[1]

    @property
    def time_scf(self) -> float:
        """自洽场迭代总耗时（秒）"""
        return self.times[2]

    @property
    def time_jk(self) -> float:
        """构建 J/K 矩阵耗时（秒）"""
        return self.times[3]

    @property
    def total_eng(self) -> float:
        """分子总能量（电子能量 + 核排斥能）"""
        return self.ele_eng + self.nuc_eng


@dataclass
class UhfRes:
    """无限制 Hartree-Fock（UHF）计算结果"""

    ele_eng: float
    """电子能量（α、β 电子能量之和，Hartree）"""
    nuc_eng: float
    """核-核排斥能（Hartree）"""
    converged: bool
    """是否自洽收敛"""
    niter: int
    """实际迭代次数"""
    delta_eng: float
    """最后一次迭代的能量变化（Hartree）"""
    coefs: Coefs
    """分子轨道系数（α 块在前、β 块在后）"""
    basis: Basis
    """基组信息"""
    form: str
    """实际使用的积分形式"""
    times: list[float]
    """各阶段耗时（秒），依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造]"""
    nela: int
    """α 电子数"""
    nelb: int
    """β 电子数"""

    @property
    def time_int1e(self) -> float:
        """单电子积分耗时（秒）"""
        return self.times[0]

    @property
    def time_int2e(self) -> float:
        """双电子积分耗时（秒）"""
        return self.times[1]

    @property
    def time_scf(self) -> float:
        """自洽场迭代总耗时（秒）"""
        return self.times[2]

    @property
    def time_jk(self) -> float:
        """构建 J/K 矩阵耗时（秒）"""
        return self.times[3]

    @property
    def total_eng(self) -> float:
        """分子总能量（电子能量 + 核排斥能）"""
        return self.ele_eng + self.nuc_eng

    @property
    def multip(self) -> int:
        """自旋多重度 `2S + 1 = n_α − n_β + 1`"""
        return self.nela - self.nelb + 1


def _build_result(mole: Mole, core_coefs, core_basis, core_result) -> tuple[Coefs, Basis]:
    """由计算结果重建分子对象，返回绑定到该分子的系数与基组包装"""
    res_mole = Mole.build(mole.atoms, mole.basis, Coefs(core_coefs, mole))
    coefs = Coefs(core_coefs, res_mole)
    basis = Basis(core_basis, res_mole)
    return coefs, basis


class RHF:
    """RHF（闭壳层 Hartree-Fock）计算器

    求解闭壳层 Hartree-Fock 方程，双电子积分由 rswfn 内部的壳层块引擎
    直接计算（直接 SCF 算法）。

    Args:
        mole: 分子对象，需带有基组信息
        guess: SCF 初猜方法，默认 `Guess.Sad`
    """

    def __init__(self, mole: Mole, guess=None) -> None:
        self.mole = mole
        self.core = _core.qmcal.hf.RHF(mole.core, guess if guess is not None else Guess.Sad)  # type: ignore

    def run(self) -> RhfRes:
        """执行 RHF 自洽场计算

        迭代求解 Hartree-Fock 方程，获得收敛的分子轨道与能量。

        Returns:
            RhfRes: 计算结果，包含能量、迭代信息、轨道系数与基组
        """
        r = self.core.run()
        coefs, basis = _build_result(self.mole, r.coefs, r.basis, r)
        return RhfRes(
            ele_eng=r.ele_eng,
            nuc_eng=r.nuc_eng,
            converged=r.converged,
            niter=r.niter,
            delta_eng=r.delta_eng,
            coefs=coefs,
            basis=basis,
            form=r.form,
            times=r.times,
        )

    def nuc_eng(self) -> float:
        """计算核-核排斥能

        Returns:
            float: 核-核排斥能（Hartree）
        """
        return self.core.nuc_eng()

    @property
    def guess(self):
        """SCF 初猜方法"""
        return self.core.guess

    @guess.setter
    def guess(self, value) -> None:
        self.core.guess = value

    @property
    def max_iter(self) -> int:
        """最大 SCF 迭代次数"""
        return self.core.max_iter

    @max_iter.setter
    def max_iter(self, value: int) -> None:
        self.core.max_iter = value

    @property
    def tol(self) -> float:
        """SCF 收敛阈值（能量变化，Hartree）"""
        return self.core.tol

    @tol.setter
    def tol(self, value: float) -> None:
        self.core.tol = value

    @property
    def screen(self) -> float:
        """双电子积分 screening 阈值"""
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


class UHF:
    """UHF（无限制 Hartree-Fock）计算器

    对 α/β 电子分别求解，适用于开壳层体系。

    Args:
        mole: 分子对象，需带有基组信息
    """

    def __init__(self, mole: Mole) -> None:
        self.mole = mole
        self.core = _core.qmcal.hf.UHF(mole.core)  # type: ignore

    def run(self) -> UhfRes:
        """执行无限制 Hartree-Fock 计算

        Returns:
            UhfRes: 计算结果，包含能量、迭代信息、轨道系数与基组
        """
        r = self.core.run()
        coefs, basis = _build_result(self.mole, r.coefs, r.basis, r)
        return UhfRes(
            ele_eng=r.ele_eng,
            nuc_eng=r.nuc_eng,
            converged=r.converged,
            niter=r.niter,
            delta_eng=r.delta_eng,
            coefs=coefs,
            basis=basis,
            form=r.form,
            times=r.times,
            nela=r.nela,
            nelb=r.nelb,
        )


def calc_rdmat(nele: int, cmat: NDArray[np.float64]) -> NDArray[np.float64]:
    """由轨道系数构造闭壳层密度矩阵

    Args:
        nele: 总电子数
        cmat: 轨道系数矩阵，形状为 (nato, nato)

    Returns:
        NDArray[np.float64]: 闭壳层密度矩阵
    """
    return _core.qmcal.hf.calc_rdmat(nele, cmat)  # type: ignore


def calc_udmat(
    nele: list[int] | tuple[int, int],
    cmat_a: NDArray[np.float64],
    cmat_b: NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """由 α/β 轨道系数构造开壳层密度矩阵

    Args:
        nele: α 与 β 电子数，形如 [nela, nelb]
        cmat_a: α 轨道系数矩阵
        cmat_b: β 轨道系数矩阵

    Returns:
        tuple[NDArray[np.float64], NDArray[np.float64]]: (α 密度矩阵, β 密度矩阵)
    """
    return _core.qmcal.hf.calc_udmat(list(nele), cmat_a, cmat_b)  # type: ignore


def rhf_ele_eng(
    dmat: NDArray[np.float64],
    hmat: NDArray[np.float64],
    fmat: NDArray[np.float64],
) -> float:
    """计算闭壳层电子能量

    Args:
        dmat: 密度矩阵，形状为 (nato, nato)
        hmat: 核心哈密顿矩阵（动能 + 核吸引），形状为 (nato, nato)
        fmat: Fock 矩阵，形状为 (nato, nato)

    Returns:
        float: 电子能量（Hartree）
    """
    return _core.qmcal.hf.rhf_ele_eng(dmat, hmat, fmat)  # type: ignore


def uhf_ele_eng(
    dmat_a: NDArray[np.float64],
    dmat_b: NDArray[np.float64],
    tmat: NDArray[np.float64],
    vmat: NDArray[np.float64],
    fmat_a: NDArray[np.float64],
    fmat_b: NDArray[np.float64],
) -> list[float]:
    """计算开壳层（无限制）电子能量

    Args:
        dmat_a: α 密度矩阵，形状为 (nato, nato)
        dmat_b: β 密度矩阵，形状为 (nato, nato)
        tmat: 动能矩阵，形状为 (nato, nato)
        vmat: 核吸引矩阵，形状为 (nato, nato)
        fmat_a: α Fock 矩阵，形状为 (nato, nato)
        fmat_b: β Fock 矩阵，形状为 (nato, nato)

    Returns:
        list[float]: `[α 电子能量, β 电子能量]`（Hartree）
    """
    return _core.qmcal.hf.uhf_ele_eng(  # type: ignore
        dmat_a, dmat_b, tmat, vmat, fmat_a, fmat_b
    )
