"""
交换关联泛函（XC）计算

对应 rswfn 的 `rsxcs` 模块，提供 DFT 计算中常用的泛函：B3LYP、PBE0、M06-L、
M06-2X、wB97XD，以及方法标签 `HF`；每个泛函在内部映射到一个或多个 libxc 分量，
由 `rsxcs` 后端求值。

- 泛函定义：`XcFunc.B3LYP`、`XcFunc.from_name("b3lyp")` 等
- 元数据：`func_infos()`、`supported()`、`supported_names()`
- 求值：`RsXcs`（整个泛函）
"""

from pywfn import _core


class XcFunc:
    """项目支持的 DFT 泛函（内部映射到 libxc 分量）

    直接使用类属性选择泛函，例如 `XcFunc.B3LYP`。
    `HF` 不是 DFT 泛函，不出现在 `supported` / `supported_names` 中，
    只为那些「需要指出波函数用的是什么泛函」的路径提供统一表示。
    """

    HF = _core.rsxcs.XcFunc.HF  # type: ignore # Hartree-Fock（无 DFT 分量）
    B3LYP = _core.rsxcs.XcFunc.B3LYP  # type: ignore # B3LYP（hyb_gga_xc_b3lyp）
    PBE0 = _core.rsxcs.XcFunc.PBE0  # type: ignore # PBE0（hyb_gga_xc_pbeh）
    M06L = _core.rsxcs.XcFunc.M06L  # type: ignore # M06-L（mgga_x_m06_l + mgga_c_m06_l）
    M062X = _core.rsxcs.XcFunc.M062X  # type: ignore # M06-2X（hyb_mgga_x_m06_2x + mgga_c_m06_2x）
    WB97XD = _core.rsxcs.XcFunc.WB97XD  # type: ignore # wB97XD（range-separated 杂化）

    @staticmethod
    def from_name(name: str) -> "_core.rsxcs.XcFunc | None":
        """从泛函名解析（忽略大小写、连字符与下划线）

        支持常用名 `B3LYP`、`PBE0`（`pbeh`/`pbe1pbe`）、`M06-L`/`m06l`、
        `M06-2X`/`m062x`、`wB97XD`，以及方法标签 `hf`/`rhf`/`uhf`。
        不接受 libxc / rsxcs 短名或其它组合写法。

        Args:
            name: 泛函名称，如 "b3lyp"

        Returns:
            _core.rsxcs.XcFunc | None: 找到时返回泛函对象，否则返回 None
        """
        return _core.rsxcs.XcFunc.from_name(name)  # type: ignore

    @staticmethod
    def name(func: "_core.rsxcs.XcFunc") -> str:
        """规范名称（如 `B3LYP`、`M06-2X`、`wB97XD`；HF 为 `HF`）

        Args:
            func: 泛函对象

        Returns:
            str: 规范名称
        """
        return func.name()

    @staticmethod
    def exact_x(func: "_core.rsxcs.XcFunc") -> float:
        """精确（Hartree-Fock）交换系数

        全局杂化泛函为混合系数 `cam_alpha`；range-separated 泛函返回长程精确
        交换系数 `cam_alpha`（完整算符请用 `exchange_weights`）。

        Args:
            func: 泛函对象

        Returns:
            float: 精确交换系数
        """
        return func.exact_x()

    @staticmethod
    def exchange_weights(func: "_core.rsxcs.XcFunc") -> tuple[float, float]:
        """精确交换算符权重 `(w_full, w_lr)`

        精确交换算符为 `w_full * (1/r12) + w_lr * erf(ω r12) / r12`（ω 为
        `cam_omega`）；全局杂化与纯泛函的 `w_lr == 0`。

        Args:
            func: 泛函对象

        Returns:
            tuple[float, float]: `(w_full, w_lr)`
        """
        return func.exchange_weights()

    @staticmethod
    def range_separation_omega(func: "_core.rsxcs.XcFunc") -> float | None:
        """若精确交换需要 range-separated（erf）积分，返回 `ω`（逆 Bohr）

        Args:
            func: 泛函对象

        Returns:
            float | None: range-separation 参数 ω；不需要时返回 None
        """
        return func.range_separation_omega()

    @staticmethod
    def cam_alpha(func: "_core.rsxcs.XcFunc") -> float:
        """libxc 的 `cam_alpha`（长程精确交换比例）

        Args:
            func: 泛函对象

        Returns:
            float: cam_alpha
        """
        return func.cam_alpha()

    @staticmethod
    def cam_beta(func: "_core.rsxcs.XcFunc") -> float:
        """libxc 的 `cam_beta`（短程精确交换附加比例）

        Args:
            func: 泛函对象

        Returns:
            float: cam_beta
        """
        return func.cam_beta()

    @staticmethod
    def cam_omega(func: "_core.rsxcs.XcFunc") -> float:
        """libxc 的 `cam_omega`（range-separation 参数，逆 Bohr）

        Args:
            func: 泛函对象

        Returns:
            float: cam_omega
        """
        return func.cam_omega()

    @staticmethod
    def is_range_separated(func: "_core.rsxcs.XcFunc") -> bool:
        """是否为 range-separated 杂化泛函

        Args:
            func: 泛函对象

        Returns:
            bool: 是 range-separated 杂化时返回 True
        """
        return func.is_range_separated()

    @staticmethod
    def is_hf(func: "_core.rsxcs.XcFunc") -> bool:
        """是否为 Hartree-Fock（没有交换相关项）

        Args:
            func: 泛函对象

        Returns:
            bool: 是 HF 时返回 True
        """
        return func.is_hf()

    @staticmethod
    def is_hybrid(func: "_core.rsxcs.XcFunc") -> bool:
        """是否为杂化泛函（含精确交换的 DFT 泛函）

        HF 的精确交换系数虽然为 1，但它没有 DFT 分量，不算杂化泛函。

        Args:
            func: 泛函对象

        Returns:
            bool: 是杂化泛函时返回 True
        """
        return func.is_hybrid()

    @staticmethod
    def needs_tau(func: "_core.rsxcs.XcFunc") -> bool:
        """是否为 meta-GGA（求值需要动能密度 `τ`）

        Args:
            func: 泛函对象

        Returns:
            bool: 是 meta-GGA 时返回 True
        """
        return func.needs_tau()

    @staticmethod
    def family(func: "_core.rsxcs.XcFunc") -> str:
        """泛函家族标签（如 `杂化 GGA`、`杂化 MGGA`、`range-separated 杂化 GGA`）

        Args:
            func: 泛函对象

        Returns:
            str: 家族标签
        """
        return func.family()

    @staticmethod
    def describe(func: "_core.rsxcs.XcFunc") -> str:
        """泛函的简要说明

        Args:
            func: 泛函对象

        Returns:
            str: 说明文本
        """
        return func.describe()


def _resolve(func: object) -> "_core.rsxcs.XcFunc":
    """把泛函名称或泛函对象统一成底层 `XcFunc` 对象"""
    if isinstance(func, str):
        core = _core.rsxcs.XcFunc.from_name(func)  # type: ignore
        if core is None:
            raise ValueError(f"未知泛函: {func}")
        return core
    return func  # type: ignore[return-value]


class FuncInfo:
    """泛函说明（用于 `qmcal dft list-funcs` 等提示）

    Args:
        core: 底层 `_core.rsxcs.FuncInfo` 对象
    """

    def __init__(self, core: "_core.rsxcs.FuncInfo") -> None:  # type: ignore
        self.core = core

    @property
    def name(self) -> str:
        """规范名称"""
        return self.core.name

    @property
    def family(self) -> str:
        """家族标签"""
        return self.core.family

    @property
    def hybrid(self) -> bool:
        """是否为杂化泛函"""
        return self.core.hybrid

    @property
    def needs_tau(self) -> bool:
        """是否为 meta-GGA（需要动能密度 τ）"""
        return self.core.needs_tau

    @property
    def exact_x(self) -> float:
        """全局/长程精确交换系数 cam_alpha"""
        return self.core.exact_x

    @property
    def cam_alpha(self) -> float:
        """长程精确交换比例"""
        return self.core.cam_alpha

    @property
    def cam_beta(self) -> float:
        """短程精确交换附加比例"""
        return self.core.cam_beta

    @property
    def cam_omega(self) -> float:
        """range-separation 参数"""
        return self.core.cam_omega

    @property
    def range_separated(self) -> bool:
        """是否为 range-separated 杂化"""
        return self.core.range_separated

    def __repr__(self) -> str:
        return self.core.__repr__()


class RsXcs:
    """泛函计算器

    由 `RsXcs.with_func` 指定具体泛函；`RsXcs()` 默认使用 B3LYP。
    泛函由外部 `rsxcs` 全部求值；精确交换算符的权重通过
    `XcFunc.exchange_weights` 提供给 KS 模块。

    Args:
        func: 泛函对象，如 `XcFunc.B3LYP`；为 None 时使用默认泛函
    """

    def __init__(self, func: "_core.rsxcs.XcFunc | None" = None) -> None:
        if func is None:
            self.core = _core.rsxcs.RsXcs()  # type: ignore
        else:
            self.core = _core.rsxcs.RsXcs.with_func(func)  # type: ignore

    @classmethod
    def with_func(cls, func: "_core.rsxcs.XcFunc") -> "RsXcs":
        """按指定泛函创建计算器

        Args:
            func: 泛函对象，如 `XcFunc.B3LYP`

        Returns:
            RsXcs: 泛函求值器
        """
        return cls(func)

    def func(self) -> "_core.rsxcs.XcFunc":
        """当前使用的泛函

        Returns:
            _core.rsxcs.XcFunc: 泛函对象
        """
        return self.core.func()

    def exact_x(self) -> float:
        """当前泛函的精确交换系数

        Returns:
            float: 0 到 1 之间的比例系数
        """
        return self.core.exact_x()

    def run(
        self,
        rho: list[float],
        sigma: list[float],
        tau: list[float] | None = None,
    ) -> tuple[list[float], list[float], list[float], list[float]]:
        """计算交换相关泛函的能量及其一阶导数

        Args:
            rho: 各格点的电子密度
            sigma: 各格点的密度梯度平方
            tau: 动能密度 `τ = ½ Σ_i |∇ψ_i|²`（闭壳层与总密度同口径）；仅
                meta-GGA 使用，其余泛函可传空列表

        Returns:
            tuple[list[float], list[float], list[float], list[float]]:
            `(zk, vrho, vsigma, vtau)`，均为与输入等长的列表；
            `vtau` 在非 meta-GGA 时为空列表
        """
        return self.core.run(rho, sigma, [] if tau is None else tau)

    def run_spin(
        self,
        rho_a: list[float],
        rho_b: list[float],
        saa: list[float],
        sbb: list[float],
        sab: list[float],
        tau_a: list[float] | None = None,
        tau_b: list[float] | None = None,
    ) -> tuple[
        list[float],
        list[float],
        list[float],
        list[float],
        list[float],
        list[float],
        list[float],
        list[float],
    ]:
        """计算自旋极化交换相关泛函的能量及其一阶导数

        Args:
            rho_a: 各格点的 α 电子密度
            rho_b: 各格点的 β 电子密度
            saa: 各格点的 sigma_aa
            sbb: 各格点的 sigma_bb
            sab: 各格点的 sigma_ab
            tau_a: α 动能密度 `τ_α`（仅 meta-GGA 使用，其余泛函可传空列表）
            tau_b: β 动能密度 `τ_β`（仅 meta-GGA 使用，其余泛函可传空列表）

        Returns:
            tuple: `(zk, vrho_a, vrho_b, vsigma_aa, vsigma_bb, vsigma_ab,
            vtau_a, vtau_b)`，均为与输入等长的列表；`vtau_a` / `vtau_b` 在
            非 meta-GGA 时为空列表
        """
        return self.core.run_spin(
            rho_a,
            rho_b,
            saa,
            sbb,
            sab,
            [] if tau_a is None else tau_a,
            [] if tau_b is None else tau_b,
        )

    def __repr__(self) -> str:
        return self.core.__repr__()


def supported() -> list["_core.rsxcs.XcFunc"]:
    """支持的 DFT 泛函列表（不含 HF）

    Returns:
        list[_core.rsxcs.XcFunc]: 泛函对象列表
    """
    return _core.rsxcs.supported()  # type: ignore


def supported_names() -> list[str]:
    """支持的 DFT 泛函名称列表（顺序与 `supported` 一致）

    Returns:
        list[str]: 泛函名称列表，可直接传给 `XcFunc.from_name`
    """
    return _core.rsxcs.supported_names()  # type: ignore


def func_infos() -> list[FuncInfo]:
    """所有支持泛函的元数据清单（顺序与 `supported` 一致）

    Returns:
        list[FuncInfo]: 泛函元数据列表
    """
    return [FuncInfo(core) for core in _core.rsxcs.func_infos()]  # type: ignore
