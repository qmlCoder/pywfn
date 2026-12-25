from typing import Any

# `_core` 是 PyO3 生成的原生扩展模块，没有完整的类型桩。
# 声明模块级 `__getattr__` 后，所有未显式声明的属性/子模块都按 `Any` 处理，
# 避免在每个调用处写 `# type: ignore`。
def __getattr__(name: str) -> Any: ...
