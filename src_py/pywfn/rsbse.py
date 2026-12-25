"""
基组读取（Basis Set Exchange）

对应 rswfn 的 `rsbse` 模块，负责从基组文件、基组文本或程序自带的 `basis/`
目录读取基组，并转换为 `pywfn.base.Basis` 对象。

- 内置基组名：`builtin_names`
- 可用基组目录：`basis_dir` / `init`
- 可用基组清单：`basis_entries` / `supported_names`
"""

from pathlib import Path

from pywfn import _core
from pywfn.base import Atoms, Basis

BASIS_EXT: str = _core.rsbse.BASIS_EXT  # type: ignore
"""基组文件扩展名"""


class BasisEntry:
    """一个可用基组：名字、是否内置、对应的文件（若有）

    Args:
        core: 底层 `_core.rsbse.BasisEntry` 对象
    """

    def __init__(self, core: "_core.rsbse.BasisEntry") -> None:  # type: ignore
        self.core = core

    @property
    def name(self) -> str:
        """基组名"""
        return self.core.name

    @property
    def builtin(self) -> bool:
        """是否为内置基组"""
        return self.core.builtin

    @property
    def file(self) -> Path | None:
        """对应的基组文件（若存在）"""
        return self.core.file

    def __repr__(self) -> str:
        return self.core.__repr__()


def from_file(path: str, atoms: Atoms) -> Basis | None:
    """从基组文件读取基组

    把 `path` 指定的基组文件内容解析为 Basis，只保留 `atoms` 中出现的元素。

    Args:
        path: 基组文件路径（如从 BSE 下载的 .gbs 文件）
        atoms: 原子集合对象，用于确定需要哪些元素的基组

    Returns:
        Basis | None: 解析失败时返回 None
    """
    core = _core.rsbse.from_file(path, atoms.core)  # type: ignore
    if core is None:
        return None
    return Basis(core, atoms.mole)


def from_name(name: str, atoms: Atoms) -> Basis | None:
    """按名称获取基组

    依次查找 `basis/` 目录中的同名文件与内置基组，名称不匹配时返回 None。

    Args:
        name: 基组名称，如 "def2-SVP"
        atoms: 原子集合对象，用于确定需要哪些元素的基组

    Returns:
        Basis | None: 名称不存在或解析失败时返回 None
    """
    core = _core.rsbse.from_name(name, atoms.core)  # type: ignore
    if core is None:
        return None
    return Basis(core, atoms.mole)


def from_text(text: str, atoms: Atoms) -> Basis | None:
    """从基组文本内容解析基组

    Args:
        text: 基组文本内容（Gaussian 格式）
        atoms: 原子集合对象，用于确定需要哪些元素的基组

    Returns:
        Basis | None: 解析失败时返回 None
    """
    core = _core.rsbse.from_text(text, atoms.core)  # type: ignore
    if core is None:
        return None
    return Basis(core, atoms.mole)


def read_basis(lines: list[str]) -> list[tuple[int, int, int, float, float]] | None:
    """从基组文本的逐行内容中解析壳层数据

    Args:
        lines: 基组文本按行拆分后的列表

    Returns:
        list[tuple[int, int, int, float, float]] | None: 解析成功时返回列表，
        每个元素为 (原子序号, 壳层序号, 角动量, 高斯指数, 收缩系数)；解析失败时返回 None
    """
    return _core.rsbse.read_basis(lines)  # type: ignore


def supported_names() -> list[str]:
    """返回所有可用的基组名称（内置 + `basis` 目录）

    Returns:
        list[str]: 基组名称列表，可直接传给 `from_name`
    """
    return _core.rsbse.supported_names()  # type: ignore


def basis_dir() -> Path:
    """基组目录：可执行文件所在目录下的 `basis` 子目录

    可用环境变量 `RSWFN_BASIS_DIR` 覆盖。

    Returns:
        Path: 基组目录路径
    """
    return _core.rsbse.basis_dir()  # type: ignore


def basis_entries() -> list[BasisEntry]:
    """列出全部可用基组（内置 + `basis` 目录中的文件），按名字排序

    Returns:
        list[BasisEntry]: 可用基组条目列表
    """
    return [BasisEntry(core) for core in _core.rsbse.basis_entries()]  # type: ignore


def builtin_names() -> list[str]:
    """内置基组名（按字母序）

    Returns:
        list[str]: 内置基组名列表
    """
    return _core.rsbse.builtin_names()  # type: ignore


def init() -> Path | None:
    """初始化基组目录：创建 `basis/`，并在首次创建时导出内置基组

    程序入口调用一次即可。

    Returns:
        Path | None: 基组目录路径；创建失败时返回 None
    """
    return _core.rsbse.init()  # type: ignore
