"""
自洽场初猜

对应 rswfn 的 `qmcal::guess` 模块，提供原子轨道归属查询、叠加原子密度（SAD）
与核心哈密顿量（Hcore）两类初猜密度矩阵的构造。
"""

import numpy as np
from numpy.typing import NDArray

from pywfn import _core
from pywfn.base.mole import Mole


class Guess:
    """SCF 初猜方法

    提供两种初猜：叠加原子密度（`Guess.Sad`）与核心哈密顿量
    （`Guess.Hcore`）。直接使用类属性选择方法，例如 `Guess.Sad`。
    """

    Sad = _core.qmcal.guess.Guess.Sad  # type: ignore # 叠加原子密度（SAD-style）
    Hcore = _core.qmcal.guess.Guess.Hcore  # type: ignore # 核心哈密顿量（1e / core）

    @staticmethod
    def from_name(name: str) -> "_core.qmcal.guess.Guess | None":
        """由名称解析初猜方法

        Args:
            name: 名称，接受 `sad`、`hcore`/`1e`/`core`/`bare-nuclei`

        Returns:
            _core.qmcal.guess.Guess | None: 初猜方法；无法识别时返回 None
        """
        return _core.qmcal.guess.Guess.from_name(name)  # type: ignore

    @staticmethod
    def name(guess: "_core.qmcal.guess.Guess") -> str:
        """初猜方法名称"""
        return guess.name()

    @staticmethod
    def dmat(
        guess: "_core.qmcal.guess.Guess",
        smat: NDArray[np.float64],
        hmat: NDArray[np.float64],
        ao_atm: list[int],
        nucs: list[int],
        nele: int,
    ) -> NDArray[np.float64]:
        """生成闭壳层（自旋求和）初猜密度矩阵

        Args:
            guess: 初猜方法
            smat: 重叠矩阵，形状为 (nato, nato)
            hmat: 核心哈密顿矩阵，形状为 (nato, nato)
            ao_atm: 每个原子轨道所属的原子索引
            nucs: 各原子的原子序数
            nele: 电子数

        Returns:
            NDArray[np.float64]: 初始密度矩阵
        """
        return guess.dmat(smat, hmat, ao_atm, nucs, nele)

    @staticmethod
    def udmat(
        guess: "_core.qmcal.guess.Guess",
        smat: NDArray[np.float64],
        hmat: NDArray[np.float64],
        ao_atm: list[int],
        nucs: list[int],
        nela: int,
        nelb: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """生成开壳层 α/β 初猜密度矩阵

        Args:
            guess: 初猜方法
            smat: 重叠矩阵，形状为 (nato, nato)
            hmat: 核心哈密顿矩阵，形状为 (nato, nato)
            ao_atm: 每个原子轨道所属的原子索引
            nucs: 各原子的原子序数
            nela: α 电子数
            nelb: β 电子数

        Returns:
            tuple[NDArray[np.float64], NDArray[np.float64]]: (α 密度矩阵, β 密度矩阵)
        """
        return guess.udmat(smat, hmat, ao_atm, nucs, nela, nelb)


def ao_owners(mole: Mole, form: str = "sph") -> list[int]:
    """返回每个原子轨道所属的原子索引

    Args:
        mole: 分子对象
        form: 基函数形式（"sph" 或 "car"）

    Returns:
        list[int]: 长度为原子轨道数的列表，每个元素是该轨道所属的原子索引
    """
    return _core.qmcal.guess.ao_owners(mole.core, form)


def sad_dmat(
    smat: NDArray[np.float64],
    hmat: NDArray[np.float64],
    ao_atm: list[int],
    nucs: list[int],
    nele: int,
) -> NDArray[np.float64] | None:
    """用叠加原子密度（SAD）方法构造初始密度矩阵

    Args:
        smat: 重叠矩阵，形状为 (nato, nato)
        hmat: 核心哈密顿矩阵，形状为 (nato, nato)
        ao_atm: 每个原子轨道所属的原子索引
        nucs: 各原子的原子序数
        nele: 电子数

    Returns:
        NDArray[np.float64] | None: 初始密度矩阵；无法构造时返回 None
    """
    return _core.qmcal.guess.sad_dmat(smat, hmat, ao_atm, nucs, nele)  # type: ignore


def hcore_cmat(
    smat: NDArray[np.float64], hmat: NDArray[np.float64]
) -> NDArray[np.float64]:
    """核心哈密顿量初猜的轨道系数矩阵 ``C = X · eigh(X H X)``，``X = S^{-1/2}``

    Args:
        smat: 重叠矩阵，形状为 (nato, nato)
        hmat: 核心哈密顿矩阵，形状为 (nato, nato)

    Returns:
        NDArray[np.float64]: 轨道系数矩阵
    """
    return _core.qmcal.guess.hcore_cmat(smat, hmat)  # type: ignore


def hcore_dmat(
    smat: NDArray[np.float64], hmat: NDArray[np.float64], nele: int
) -> NDArray[np.float64]:
    """核心哈密顿量初猜的闭壳层密度矩阵

    Args:
        smat: 重叠矩阵，形状为 (nato, nato)
        hmat: 核心哈密顿矩阵，形状为 (nato, nato)
        nele: 电子数

    Returns:
        NDArray[np.float64]: 初始密度矩阵
    """
    return _core.qmcal.guess.hcore_dmat(smat, hmat, nele)  # type: ignore
