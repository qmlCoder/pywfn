"""
计算DFT格点

镜像自 Rust 模块 `src_rs/gridprop/dftgrid.rs` 的结构，不包含实际代码逻辑。
"""

from numpy import ndarray

from pywfn import _core
from pywfn.base.mole import Mole


class Calculator:
    def __init__(self, mole: Mole) -> None:
        self.mole = mole
        self.core = _core.props.gridprop.dftgrid.Calculator(mole.core)  # type: ignore

    def atm_grids(
        self, iatm: int, nrad: int, lsph: int
    ) -> tuple[ndarray, ndarray, ndarray]:
        """计算指定原子的 DFT 格点坐标、权重与径向半径。

        Args:
            iatm: 原子索引（从 0 开始）
            nrad: 径向格点数量
            lsph: 球面格点等级（`datas.lebedev.NSPH` 的下标）

        Returns:
            (格点坐标, 格点权重, 各格点径向半径) 三元组
        """
        return self.core.atm_grids(iatm, nrad, lsph)

    def a2m_weits(
        self,
        iatm: int,
        atm_grids: list[list[float]],
        atm_weits: list[float],
    ) -> list[float]:
        """将原子格点权重转换为分子格点权重（Becke 权重）。

        Args:
            iatm: 原子索引（从 0 开始）
            atm_grids: 该原子的格点坐标列表
            atm_weits: 该原子的初始格点权重

        Returns:
            Becke 权重列表，用于分子数值积分
        """
        return self.core.a2m_weits(iatm, atm_grids, atm_weits)

    def mol_grids(
        self, nrad: int, lsph: int
    ) -> tuple[ndarray, ndarray, list[int], ndarray]:
        """计算整个分子的 DFT 格点及权重。

        遍历所有原子生成径向-球面格点，计算 Becke 权重后合并为分子格点。

        Args:
            nrad: 径向格点数量
            lsph: 球面格点等级（`datas.lebedev.NSPH` 的下标，例如 74 对应 302 点）

        Returns:
            (分子格点坐标, 分子格点权重, 格点所属原子索引, 格点径向半径) 四元组
            坐标数组形状为 (N, 3)，权重与半径数组形状为 (N,)
        """
        return self.core.mol_grids(nrad, lsph)

    def frag_grids(self, frag: list[int]) -> tuple[ndarray, ndarray]:
        """计算分子片段（指定原子集合）的 DFT 格点及权重。

        Args:
            frag: 片段包含的原子索引列表

        Returns:
            (片段格点坐标, 片段格点权重) 二元组
        """
        return self.core.frag_grids(frag)

    def elm_grids(
        self, nuc: int, nrad: int, lsph: int
    ) -> tuple[ndarray, list[float]]:
        """按元素类型计算 DFT 格点

        Args:
            nuc: 原子序数
            nrad: 径向格点数量
            lsph: 球面格点等级（`datas.lebedev.NSPH` 的下标）

        Returns:
            (格点坐标, 格点权重) 二元组
        """
        return self.core.elm_grids(nuc, nrad, lsph)


def rad_grids(R: float, nrad: int) -> tuple[ndarray, ndarray]:
    """计算 DFT 原子径向格点及其权重。

    Args:
        R: 原子半径
        nrad: 径向格点数量

    Returns:
        (径向格点, 径向权重) 二元组
    """
    return _core.props.gridprop.dftgrid.rad_grids(R, nrad)  # type: ignore
