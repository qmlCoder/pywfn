"""
Kohn-Sham（DFT）计算

对应 rswfn 的 `qmcal::ks` 模块，提供统一的 Kohn-Sham 自洽场计算器 `DFT`
（通过 `Spin.Rks` / `Spin.Uks` 选择闭壳层或自旋极化路径）、格点与密度
数据结构，以及由矩阵计算电子能量、由格点值计算密度与交换相关矩阵的工具函数。
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from pywfn import _core
from pywfn.base import Ato, Atoms, Basis, Coefs, Mole
from pywfn.qmcal.guess import Guess

MAX_MEM: int = _core.qmcal.ks.MAX_MEM  # type: ignore
"""双电子积分块允许占用的默认最大内存（字节）"""
MAX_SCF: int = _core.qmcal.ks.MAX_SCF  # type: ignore
"""默认最大 SCF 迭代次数"""
SCREEN: float = _core.qmcal.ks.SCREEN  # type: ignore
"""默认 Schwarz 筛选阈值"""


class Spin:
    """自旋类型：闭壳层（`Spin.Rks`）或自旋极化（`Spin.Uks`）"""

    Rks = _core.qmcal.ks.Spin.Rks  # type: ignore
    Uks = _core.qmcal.ks.Spin.Uks  # type: ignore


class GridBlock:
    """数值积分格点分块信息

    描述数值积分格点中属于同一个原子的一段连续格点，用于按原子分批
    计算交换相关泛函。

    Args:
        p0: 分块起始格点索引
        p1: 分块结束格点索引
        atm: 该分块所属的原子索引
        rmin: 分块内离原子核的最近距离
        rmax: 分块内离原子核的最远距离
        eaos: 块内值得计算的原子轨道下标列表
    """

    def __init__(
        self,
        p0: int,
        p1: int,
        atm: int,
        rmin: float,
        rmax: float,
        eaos: list[int],
    ) -> None:
        self.core = _core.qmcal.ks.GridBlock(p0, p1, atm, rmin, rmax, eaos)  # type: ignore

    @property
    def p0(self) -> int:
        """分块起始格点索引"""
        return self.core.p0

    @property
    def p1(self) -> int:
        """分块结束格点索引"""
        return self.core.p1

    @property
    def atm(self) -> int:
        """该分块所属的原子索引"""
        return self.core.atm

    @property
    def rmin(self) -> float:
        """分块内离原子核的最近距离"""
        return self.core.rmin

    @property
    def rmax(self) -> float:
        """分块内离原子核的最远距离"""
        return self.core.rmax

    @property
    def eaos(self) -> list[int]:
        """块内值得计算的原子轨道下标列表"""
        return self.core.eaos

    @staticmethod
    def batch_size(nato: int) -> int:
        """给定原子轨道数时建议的每块格点数

        Args:
            nato: 原子轨道数量

        Returns:
            int: 建议的每块格点数
        """
        return _core.qmcal.ks.GridBlock.batch_size(nato)  # type: ignore

    def __repr__(self) -> str:
        return self.core.__repr__()


class RksRho:
    """闭壳层（RKS）格点密度结果

    Args:
        core: 底层 `_core.qmcal.ks.RksRho` 对象
    """

    def __init__(self, core: "_core.qmcal.ks.RksRho") -> None:  # type: ignore
        self.core = core

    @property
    def rho(self) -> list[float]:
        """各格点电子密度"""
        return self.core.rho

    @property
    def grad(self) -> NDArray[np.float64]:
        """各格点密度梯度，形状为 (ngrid, 3)"""
        return self.core.grad

    @property
    def sigma(self) -> list[float]:
        """各格点 |∇ρ|²"""
        return self.core.sigma

    @property
    def tau(self) -> list[float]:
        """各格点动能密度 τ（仅 meta-GGA 计算，否则为空）"""
        return self.core.tau


class UksRho:
    """自旋极化（UKS）格点密度结果

    Args:
        core: 底层 `_core.qmcal.ks.UksRho` 对象
    """

    def __init__(self, core: "_core.qmcal.ks.UksRho") -> None:  # type: ignore
        self.core = core

    @property
    def rho_a(self) -> list[float]:
        """α 电子密度"""
        return self.core.rho_a

    @property
    def rho_b(self) -> list[float]:
        """β 电子密度"""
        return self.core.rho_b

    @property
    def grad_a(self) -> NDArray[np.float64]:
        """α 密度梯度，形状为 (ngrid, 3)"""
        return self.core.grad_a

    @property
    def grad_b(self) -> NDArray[np.float64]:
        """β 密度梯度，形状为 (ngrid, 3)"""
        return self.core.grad_b

    @property
    def sigma_aa(self) -> list[float]:
        """α 密度梯度内积 `∇ρ_α · ∇ρ_α`"""
        return self.core.sigma_aa

    @property
    def sigma_bb(self) -> list[float]:
        """β 密度梯度内积 `∇ρ_β · ∇ρ_β`"""
        return self.core.sigma_bb

    @property
    def sigma_ab(self) -> list[float]:
        """α/β 密度梯度交叉内积 `∇ρ_α · ∇ρ_β`"""
        return self.core.sigma_ab

    @property
    def tau_a(self) -> list[float]:
        """α 动能密度 τ_α（仅 meta-GGA 计算，否则为空）"""
        return self.core.tau_a

    @property
    def tau_b(self) -> list[float]:
        """β 动能密度 τ_β（仅 meta-GGA 计算，否则为空）"""
        return self.core.tau_b


@dataclass
class DftRes:
    """KS-DFT 计算结果（RKS / UKS 共用）"""

    ele_eng: float
    """电子能量（包含交换相关能）"""
    xc_eng: float
    """交换相关能"""
    nuc_eng: float
    """核-核排斥能"""
    func: "_core.rsxcs.XcFunc"  # type: ignore
    """交换相关泛函"""
    converged: bool
    """是否自洽收敛"""
    niter: int
    """实际迭代次数"""
    delta_eng: float
    """最后一次迭代的能量变化（Hartree）"""
    coefs: Coefs
    """分子轨道系数"""
    basis: Basis
    """与系数形式一致的基组"""
    form: str
    """实际使用的积分形式"""
    ngrid: int
    """数值积分格点数量"""
    times: list[float]
    """各阶段耗时（秒），依次为 [单电子积分, 双电子积分, SCF 迭代, J/K 构造, 格点部分]"""
    spin_sq: float
    """⟨S²⟩ 期望值；闭壳层为 0"""

    @property
    def total_eng(self) -> float:
        """分子总能量（电子能量 + 核排斥能）"""
        return self.ele_eng + self.nuc_eng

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
    def time_grid(self) -> float:
        """数值积分耗时（秒）"""
        return self.times[4]


class DFT:
    """Kohn-Sham（DFT）计算器

    Args:
        mole: 分子对象，需带有基组信息
        func: 泛函对象（`pywfn.rsxcs.XcFunc` 的成员）或泛函名称字符串
        nrad: 径向格点数
        nsph: 球面格点数
        prune: 是否对格点做裁剪
        guess: SCF 初猜方法（`pywfn.qmcal.guess.Guess` 的成员）
        spin: 自旋类型（`Spin.Rks` 或 `Spin.Uks`）
    """

    def __init__(
        self,
        mole: Mole,
        func: object,
        nrad: int,
        nsph: int,
        prune: bool,
        guess: object,
        spin: object,
    ) -> None:
        from pywfn.rsxcs import _resolve

        self.mole = mole
        self.core = _core.qmcal.ks.DFT(  # type: ignore
            mole.core, _resolve(func), nrad, nsph, prune, guess, spin
        )

    @classmethod
    def new_rks(
        cls,
        mole: Mole,
        func: object,
        nrad: int,
        nsph: int,
        prune: bool,
        guess: object,
    ) -> "DFT":
        """创建闭壳层（RKS）Kohn-Sham 计算器

        Args:
            mole: 分子对象
            func: 泛函对象或名称字符串
            nrad: 径向格点数
            nsph: 球面格点数
            prune: 是否对格点做裁剪
            guess: SCF 初猜方法

        Returns:
            DFT: Kohn-Sham 计算器
        """
        from pywfn.rsxcs import _resolve

        obj = cls.__new__(cls)
        obj.mole = mole
        obj.core = _core.qmcal.ks.DFT.new_rks(  # type: ignore
            mole.core, _resolve(func), nrad, nsph, prune, guess
        )
        return obj

    @classmethod
    def new_uks(
        cls,
        mole: Mole,
        func: object,
        nrad: int,
        nsph: int,
        prune: bool,
        guess: object,
    ) -> "DFT":
        """创建自旋极化（UKS）Kohn-Sham 计算器

        Args:
            mole: 分子对象
            func: 泛函对象或名称字符串
            nrad: 径向格点数
            nsph: 球面格点数
            prune: 是否对格点做裁剪
            guess: SCF 初猜方法

        Returns:
            DFT: Kohn-Sham 计算器
        """
        from pywfn.rsxcs import _resolve

        obj = cls.__new__(cls)
        obj.mole = mole
        obj.core = _core.qmcal.ks.DFT.new_uks(  # type: ignore
            mole.core, _resolve(func), nrad, nsph, prune, guess
        )
        return obj

    def eao_stats(self) -> tuple[int, float, int]:
        """显著 AO 路径的统计信息

        Returns:
            tuple[int, float, int]: `(块数, 平均每块 AO 数, 最大每块 AO 数)`
        """
        return self.core.eao_stats()

    def calc_rho(self, dmat: NDArray[np.float64]) -> RksRho:
        """计算所有格点处的电子密度、密度梯度与 `|∇ρ|²`

        Args:
            dmat: 密度矩阵，形状为 (nato, nato)

        Returns:
            RksRho: 格点密度结果
        """
        return RksRho(self.core.calc_rho(dmat))

    def calc_xcmat(
        self,
        vrhos: list[float] | NDArray[np.float64],
        vsigmas: list[float] | NDArray[np.float64],
        vtaus: list[float] | NDArray[np.float64],
        rho1s: list[list[float]] | NDArray[np.float64],
    ) -> NDArray[np.float64]:
        """由格点上的交换相关势构造交换相关矩阵

        Args:
            vrhos: 各格点 `v_ρ`
            vsigmas: 各格点 `v_σ`
            vtaus: 各格点 `v_τ`（仅 meta-GGA 使用，其余泛函可传空列表）
            rho1s: 各格点密度梯度，形状为 (ngrid, 3)

        Returns:
            NDArray[np.float64]: 交换相关矩阵，形状为 (nato, nato)
        """
        rho1s_list = np.asarray(rho1s, dtype=np.float64).reshape(-1, 3).tolist()
        return self.core.calc_xcmat(
            np.asarray(vrhos, dtype=np.float64).tolist(),
            np.asarray(vsigmas, dtype=np.float64).tolist(),
            np.asarray(vtaus, dtype=np.float64).tolist(),
            rho1s_list,
        )

    def grid_ele(self, dmat: NDArray[np.float64]) -> float:
        """给定密度矩阵，返回格点上积分得到的电子数

        Args:
            dmat: 密度矩阵，形状为 (nato, nato)

        Returns:
            float: 格点积分得到的电子数
        """
        return self.core.grid_ele(dmat)

    def run(self) -> DftRes:
        """执行 KS-DFT 自洽场计算

        Returns:
            DftRes: 计算结果
        """
        r = self.core.run()
        # 由计算结果重建分子对象，得到绑定到该分子的系数与基组包装
        res_mole = Mole.build(
            self.mole.atoms, self.mole.basis, Coefs(r.coefs, self.mole)
        )
        return DftRes(
            ele_eng=r.ele_eng,
            xc_eng=r.xc_eng,
            nuc_eng=r.nuc_eng,
            func=r.func,
            converged=r.converged,
            niter=r.niter,
            delta_eng=r.delta_eng,
            coefs=Coefs(r.coefs, res_mole),
            basis=Basis(r.basis, res_mole),
            form=r.form,
            ngrid=r.ngrid,
            times=r.times,
            spin_sq=r.spin_sq,
        )

    def calc_rho_spin(
        self, dmat_a: NDArray[np.float64], dmat_b: NDArray[np.float64]
    ) -> UksRho:
        """计算所有格点处的 α/β 密度、梯度与梯度内积

        Args:
            dmat_a: α 密度矩阵
            dmat_b: β 密度矩阵

        Returns:
            UksRho: 自旋极化格点密度结果
        """
        return UksRho(self.core.calc_rho_spin(dmat_a, dmat_b))

    def spin_sq(
        self,
        dmat_a: NDArray[np.float64],
        dmat_b: NDArray[np.float64],
        smat: NDArray[np.float64],
    ) -> float:
        """计算 `⟨S²⟩ = s_z(s_z+1) + n_β − Tr(D_α S D_β S)`

        Args:
            dmat_a: α 密度矩阵
            dmat_b: β 密度矩阵
            smat: 重叠矩阵

        Returns:
            float: ⟨S²⟩ 期望值
        """
        return self.core.spin_sq(dmat_a, dmat_b, smat)

    @property
    def mole(self) -> Mole:
        """分子对象"""
        return self._mole

    @mole.setter
    def mole(self, value: Mole) -> None:
        self._mole = value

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

    @property
    def nsph(self) -> int:
        """球面格点数"""
        return self.core.nsph

    @property
    def max_iter(self) -> int:
        """最大 SCF 迭代次数"""
        return self.core.max_iter

    @max_iter.setter
    def max_iter(self, value: int) -> None:
        self.core.max_iter = value

    @property
    def tol(self) -> float:
        """SCF 收敛阈值"""
        return self.core.tol

    @tol.setter
    def tol(self, value: float) -> None:
        self.core.tol = value

    @property
    def grids(self) -> NDArray[np.float64]:
        """数值积分格点坐标，形状为 (ngrid, 3)"""
        return self.core.grids

    @property
    def weits(self) -> NDArray[np.float64]:
        """数值积分格点权重"""
        return self.core.weits

    @property
    def ngrid(self) -> int:
        """数值积分格点数量"""
        return self.core.ngrid

    @property
    def nato(self) -> int:
        """原子轨道数量"""
        return self.core.nato

    @property
    def chi0(self) -> NDArray[np.float64]:
        """原子轨道在格点上的取值（展平）"""
        return self.core.chi0

    @property
    def chi1(self) -> NDArray[np.float64]:
        """原子轨道在格点上的梯度分量（展平）"""
        return self.core.chi1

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

    @property
    def atm_dist(self) -> list[float]:
        """各原子间距"""
        return self.core.atm_dist

    @property
    def ato_atms(self) -> list[int]:
        """每个原子轨道所属的原子索引"""
        return self.core.ato_atms

    @property
    def ato_rads(self) -> list[float]:
        """每个原子轨道的有效半径"""
        return self.core.ato_rads

    @property
    def atm_atos(self) -> list[list[int]]:
        """每个原子拥有的原子轨道索引"""
        return self.core.atm_atos

    @property
    def grid_atm(self) -> list[int]:
        """每个格点所属的原子索引"""
        return self.core.grid_atm

    @property
    def grid_dis(self) -> list[float]:
        """每个格点离所属原子的距离"""
        return self.core.grid_dis

    @property
    def blocks(self) -> list[GridBlock]:
        """格点分块信息"""
        result: list[GridBlock] = []
        for core in self.core.blocks:
            block = GridBlock.__new__(GridBlock)
            block.core = core
            result.append(block)
        return result

    @property
    def guess(self):
        """SCF 初猜方法"""
        return self.core.guess

    @guess.setter
    def guess(self, value) -> None:
        self.core.guess = value

    @property
    def spin(self):
        """自旋类型"""
        return self.core.spin

    @spin.setter
    def spin(self, value) -> None:
        self.core.spin = value


def ato_wfn_car(
    atoms: Atoms, ato: Ato, grid: list[float] | NDArray[np.float64]
) -> tuple[float, list[float]]:
    """计算单个笛卡尔原子轨道在某格点处的取值与一阶导数

    Args:
        atoms: 原子集合
        ato: 原子轨道对象
        grid: 格点坐标 [x, y, z]

    Returns:
        tuple[float, list[float]]: `(取值, 梯度)`
    """
    return _core.qmcal.ks.ato_wfn_car(  # type: ignore
        atoms.core, ato.core, [float(v) for v in grid]
    )


def ato_wfn_raw(
    mole: Mole, grid: list[float] | NDArray[np.float64]
) -> tuple[list[float], list[float]]:
    """计算某个格点处所有原子轨道（raw 形式）的取值与一阶导数

    Args:
        mole: 分子对象
        grid: 格点坐标 [x, y, z]

    Returns:
        tuple[list[float], list[float]]: `(取值列表, 梯度列表)`
    """
    return _core.qmcal.ks.ato_wfn_raw(mole.core, [float(v) for v in grid])  # type: ignore


def rks_ele_eng(
    dmat: NDArray[np.float64],
    hmat: NDArray[np.float64],
    jmat: NDArray[np.float64],
    kmat: NDArray[np.float64],
    exact_x: float,
    xc_eng: float,
) -> float:
    """计算闭壳层 Kohn-Sham 电子能量

    Args:
        dmat: 密度矩阵，形状为 (nato, nato)
        hmat: 核心哈密顿矩阵，形状为 (nato, nato)
        jmat: 库仑矩阵，形状为 (nato, nato)
        kmat: 交换矩阵，形状为 (nato, nato)
        exact_x: 精确交换的混合系数
        xc_eng: 交换相关能（Hartree）

    Returns:
        float: 电子能量（Hartree）
    """
    return _core.qmcal.ks.rks_ele_eng(  # type: ignore
        dmat, hmat, jmat, kmat, exact_x, xc_eng
    )


def rks_ele_eng_kex(
    dmat: NDArray[np.float64],
    hmat: NDArray[np.float64],
    jmat: NDArray[np.float64],
    kex: NDArray[np.float64],
    xc_eng: float,
) -> float:
    """使用已加权精确交换矩阵 `K_ex` 的闭壳层 KS 电子能量

    返回 `E = Tr(DH) + ½Tr(DJ) − ¼Tr(DK_ex) + E_xc`。

    Args:
        dmat: 密度矩阵，形状为 (nato, nato)
        hmat: 核心哈密顿矩阵，形状为 (nato, nato)
        jmat: 库仑矩阵，形状为 (nato, nato)
        kex: 已加权的精确交换矩阵，形状为 (nato, nato)
        xc_eng: 交换相关能（Hartree）

    Returns:
        float: 电子能量（Hartree）
    """
    return _core.qmcal.ks.rks_ele_eng_kex(  # type: ignore
        dmat, hmat, jmat, kex, xc_eng
    )


def uks_ele_eng(
    dmat: NDArray[np.float64],
    hmat: NDArray[np.float64],
    jmat: NDArray[np.float64],
    dmat_a: NDArray[np.float64],
    dmat_b: NDArray[np.float64],
    kmat_a: NDArray[np.float64],
    kmat_b: NDArray[np.float64],
    exact_x: float,
    xc_eng: float,
) -> float:
    """计算自旋极化 Kohn-Sham 电子能量

    Args:
        dmat: 总密度矩阵，形状为 (nato, nato)
        hmat: 核心哈密顿矩阵，形状为 (nato, nato)
        jmat: 库仑矩阵，形状为 (nato, nato)
        dmat_a: α 密度矩阵，形状为 (nato, nato)
        dmat_b: β 密度矩阵，形状为 (nato, nato)
        kmat_a: α 交换矩阵，形状为 (nato, nato)
        kmat_b: β 交换矩阵，形状为 (nato, nato)
        exact_x: 精确交换的混合系数
        xc_eng: 交换相关能（Hartree）

    Returns:
        float: 电子能量（Hartree）
    """
    return _core.qmcal.ks.uks_ele_eng(  # type: ignore
        dmat, hmat, jmat, dmat_a, dmat_b, kmat_a, kmat_b, exact_x, xc_eng
    )


def uks_ele_eng_kex(
    dmat: NDArray[np.float64],
    hmat: NDArray[np.float64],
    jmat: NDArray[np.float64],
    dmat_a: NDArray[np.float64],
    dmat_b: NDArray[np.float64],
    kex_a: NDArray[np.float64],
    kex_b: NDArray[np.float64],
    xc_eng: float,
) -> float:
    """使用已加权精确交换矩阵 `K_ex,α/β` 的开壳层 KS 电子能量

    返回 `E = Tr(DH) + ½Tr(DJ) − ½[Tr(D_α K_ex,α) + Tr(D_β K_ex,β)] + E_xc`。

    Args:
        dmat: 总密度矩阵，形状为 (nato, nato)
        hmat: 核心哈密顿矩阵，形状为 (nato, nato)
        jmat: 库仑矩阵，形状为 (nato, nato)
        dmat_a: α 密度矩阵，形状为 (nato, nato)
        dmat_b: β 密度矩阵，形状为 (nato, nato)
        kex_a: α 已加权精确交换矩阵，形状为 (nato, nato)
        kex_b: β 已加权精确交换矩阵，形状为 (nato, nato)
        xc_eng: 交换相关能（Hartree）

    Returns:
        float: 电子能量（Hartree）
    """
    return _core.qmcal.ks.uks_ele_eng_kex(  # type: ignore
        dmat, hmat, jmat, dmat_a, dmat_b, kex_a, kex_b, xc_eng
    )


def rks_rho_eao(
    chi0: list[float] | NDArray[np.float64],
    chi1: list[float] | NDArray[np.float64],
    ngrid: int,
    nato: int,
    dmat: NDArray[np.float64],
    blocks: list[GridBlock],
    with_tau: bool,
) -> RksRho:
    """由展平的原子轨道取值、梯度与密度矩阵计算闭壳层格点密度

    Args:
        chi0: 原子轨道在格点上的取值（展平）
        chi1: 原子轨道在格点上的梯度分量（展平）
        ngrid: 格点数量
        nato: 原子轨道数量
        dmat: 密度矩阵
        blocks: 格点分块列表
        with_tau: 是否同时计算动能密度 τ（meta-GGA 需要）

    Returns:
        RksRho: 格点密度结果
    """
    core = _core.qmcal.ks.rks_rho_eao(  # type: ignore
        np.asarray(chi0, dtype=np.float64).tolist(),
        np.asarray(chi1, dtype=np.float64).tolist(),
        ngrid,
        nato,
        dmat,
        [block.core for block in blocks],
        with_tau,
    )
    return RksRho(core)


def rks_xc_eng(
    rho: RksRho,
    zk: list[float] | NDArray[np.float64],
    weits: list[float] | NDArray[np.float64],
) -> float:
    """计算闭壳层交换相关能

    Args:
        rho: 格点密度结果
        zk: 各格点的交换相关能量密度
        weits: 格点权重

    Returns:
        float: 交换相关能（Hartree）
    """
    return _core.qmcal.ks.rks_xc_eng(  # type: ignore
        rho.core,
        np.asarray(zk, dtype=np.float64).tolist(),
        np.asarray(weits, dtype=np.float64).tolist(),
    )


def rks_xcmat_eao(
    chi0: list[float] | NDArray[np.float64],
    chi1: list[float] | NDArray[np.float64],
    ngrid: int,
    weits: list[float] | NDArray[np.float64],
    vrhos: list[float] | NDArray[np.float64],
    vsigmas: list[float] | NDArray[np.float64],
    vtaus: list[float] | NDArray[np.float64],
    rho1s: list[list[float]] | NDArray[np.float64],
    blocks: list[GridBlock],
) -> NDArray[np.float64]:
    """由格点上的交换相关势构造闭壳层交换相关矩阵

    Args:
        chi0: 原子轨道在格点上的取值（展平）
        chi1: 原子轨道在格点上的梯度分量（展平）
        ngrid: 格点数量
        weits: 格点权重
        vrhos: 各格点 `v_ρ`
        vsigmas: 各格点 `v_σ`
        vtaus: 各格点 `v_τ`（仅 meta-GGA 使用，其余泛函可传空列表）
        rho1s: 各格点密度梯度，形状为 (ngrid, 3)
        blocks: 格点分块列表

    Returns:
        NDArray[np.float64]: 交换相关矩阵
    """
    return _core.qmcal.ks.rks_xcmat_eao(  # type: ignore
        np.asarray(chi0, dtype=np.float64).tolist(),
        np.asarray(chi1, dtype=np.float64).tolist(),
        ngrid,
        np.asarray(weits, dtype=np.float64).tolist(),
        np.asarray(vrhos, dtype=np.float64).tolist(),
        np.asarray(vsigmas, dtype=np.float64).tolist(),
        np.asarray(vtaus, dtype=np.float64).tolist(),
        np.asarray(rho1s, dtype=np.float64).reshape(-1, 3).tolist(),
        [block.core for block in blocks],
    )


def uks_rho_eao(
    chi0: list[float] | NDArray[np.float64],
    chi1: list[float] | NDArray[np.float64],
    ngrid: int,
    nato: int,
    dmat_a: NDArray[np.float64],
    dmat_b: NDArray[np.float64],
    blocks: list[GridBlock],
    with_tau: bool,
) -> UksRho:
    """由展平的原子轨道取值、梯度与密度矩阵计算自旋极化格点密度

    Args:
        chi0: 原子轨道在格点上的取值（展平）
        chi1: 原子轨道在格点上的梯度分量（展平）
        ngrid: 格点数量
        nato: 原子轨道数量
        dmat_a: α 密度矩阵
        dmat_b: β 密度矩阵
        blocks: 格点分块列表
        with_tau: 是否同时计算 α/β 动能密度 τ_α/τ_β（meta-GGA 需要）

    Returns:
        UksRho: 自旋极化格点密度结果
    """
    core = _core.qmcal.ks.uks_rho_eao(  # type: ignore
        np.asarray(chi0, dtype=np.float64).tolist(),
        np.asarray(chi1, dtype=np.float64).tolist(),
        ngrid,
        nato,
        dmat_a,
        dmat_b,
        [block.core for block in blocks],
        with_tau,
    )
    return UksRho(core)


def uks_xc_eng(
    rho: UksRho,
    zk: list[float] | NDArray[np.float64],
    weits: list[float] | NDArray[np.float64],
) -> float:
    """计算自旋极化交换相关能

    Args:
        rho: 自旋极化格点密度结果
        zk: 各格点的交换相关能量密度
        weits: 格点权重

    Returns:
        float: 交换相关能（Hartree）
    """
    return _core.qmcal.ks.uks_xc_eng(  # type: ignore
        rho.core,
        np.asarray(zk, dtype=np.float64).tolist(),
        np.asarray(weits, dtype=np.float64).tolist(),
    )


def uks_xcmat_eao(
    chi0: list[float] | NDArray[np.float64],
    chi1: list[float] | NDArray[np.float64],
    ngrid: int,
    weits: list[float] | NDArray[np.float64],
    blocks: list[GridBlock],
    rho: UksRho,
    vr_a: list[float] | NDArray[np.float64],
    vr_b: list[float] | NDArray[np.float64],
    vs_aa: list[float] | NDArray[np.float64],
    vs_bb: list[float] | NDArray[np.float64],
    vs_ab: list[float] | NDArray[np.float64],
    vt_a: list[float] | NDArray[np.float64],
    vt_b: list[float] | NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """由格点上的交换相关势构造自旋极化交换相关矩阵

    Args:
        chi0: 原子轨道在格点上的取值（展平）
        chi1: 原子轨道在格点上的梯度分量（展平）
        ngrid: 格点数量
        weits: 格点权重
        blocks: 格点分块列表
        rho: 自旋极化格点密度结果
        vr_a: α 格点势 `v_ρa`
        vr_b: β 格点势 `v_ρb`
        vs_aa: `v_σaa`
        vs_bb: `v_σbb`
        vs_ab: `v_σab`
        vt_a: α 格点势 `v_τa`（仅 meta-GGA 使用，其余泛函可传空列表）
        vt_b: β 格点势 `v_τb`（仅 meta-GGA 使用，其余泛函可传空列表）

    Returns:
        tuple[NDArray[np.float64], NDArray[np.float64]]: (α 交换相关矩阵, β 交换相关矩阵)
    """
    return _core.qmcal.ks.uks_xcmat_eao(  # type: ignore
        np.asarray(chi0, dtype=np.float64).tolist(),
        np.asarray(chi1, dtype=np.float64).tolist(),
        ngrid,
        np.asarray(weits, dtype=np.float64).tolist(),
        [block.core for block in blocks],
        rho.core,
        np.asarray(vr_a, dtype=np.float64).tolist(),
        np.asarray(vr_b, dtype=np.float64).tolist(),
        np.asarray(vs_aa, dtype=np.float64).tolist(),
        np.asarray(vs_bb, dtype=np.float64).tolist(),
        np.asarray(vs_ab, dtype=np.float64).tolist(),
        np.asarray(vt_a, dtype=np.float64).tolist(),
        np.asarray(vt_b, dtype=np.float64).tolist(),
    )
