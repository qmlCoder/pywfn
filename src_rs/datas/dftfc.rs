//! LDA 交换相关泛函（Dirac）能量与导数计算。
//!
//! 与 rswfn 的 `datas::dftfc` 对齐；该模块目前没有公开接口。

use pyo3::prelude::*;

pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "dftfc")?;
    parent_module.add_submodule(&m)
}
