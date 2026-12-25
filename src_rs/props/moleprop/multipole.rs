//! 多极矩计算。
//!
//! 与 rswfn 的 `props::moleprop::multipole` 对齐；该模块目前没有公开接口。

use pyo3::prelude::*;

pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "multipole")?;
    parent_module.add_submodule(&m)
}

#[pymodule]
pub mod multipole {}
