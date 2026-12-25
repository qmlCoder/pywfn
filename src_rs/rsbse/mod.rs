//! Basis Set Exchange（BSE）基组读取模块。
//!
//! 对应 `rswfn_api::rsbse`，负责从网络、文件或文本中读取基组并转换为 `Basis`。

use std::path::PathBuf;

use crate::base::{Atoms, Basis};
use pyo3::prelude::*;
use rswfn_api;

/// 一个可用基组：名字、是否内置、对应的文件（若有）
#[pyclass]
pub struct BasisEntry {
    core: rswfn_api::rsbse::BasisEntry,
}

#[pymethods]
impl BasisEntry {
    /// 基组名
    #[getter]
    pub fn name(&self) -> String {
        self.core.name.clone()
    }

    /// 是否为内置基组
    #[getter]
    pub fn builtin(&self) -> bool {
        self.core.builtin
    }

    /// 对应的基组文件（若存在）
    #[getter]
    pub fn file(&self) -> Option<PathBuf> {
        self.core.file.clone()
    }

    pub fn __repr__(&self) -> String {
        format!(
            "BasisEntry(name={:?}, builtin={}, file={:?})",
            self.core.name, self.core.builtin, self.core.file
        )
    }
}

/// 从基组文件读取基组
///
/// 把 `path` 指定的基组文件内容解析为 `Basis`，仅保留 `atoms` 中出现的元素。
/// 该函数不设置超时，读取大文件或网络文件可能耗时较长。
#[pyfunction]
pub fn from_file(path: String, atoms: PyRef<'_, Atoms>) -> Option<Basis> {
    rswfn_api::rsbse::from_file(&path, &atoms.core).map(|basis| Basis { core: basis })
}

/// 按名称从 Basis Set Exchange 下载并解析基组
#[pyfunction]
pub fn from_name(name: String, atoms: PyRef<'_, Atoms>) -> Option<Basis> {
    rswfn_api::rsbse::from_name(&name, &atoms.core).map(|basis| Basis { core: basis })
}

/// 从基组文本内容解析基组
#[pyfunction]
pub fn from_text(text: String, atoms: PyRef<'_, Atoms>) -> Option<Basis> {
    rswfn_api::rsbse::from_text(&text, &atoms.core).map(|basis| Basis { core: basis })
}

/// 从基组文本的逐行内容中解析壳层数据
#[pyfunction]
pub fn read_basis(lines: Vec<String>) -> Option<Vec<(usize, usize, usize, f64, f64)>> {
    rswfn_api::rsbse::read_basis(&lines)
}

/// 返回所有支持的基组名称
#[pyfunction]
pub fn supported_names() -> Vec<String> {
    rswfn_api::rsbse::supported_names()
}

/// 基组目录
#[pyfunction]
pub fn basis_dir() -> PathBuf {
    rswfn_api::rsbse::basis_dir()
}

/// 列出全部可用基组（内置 + `basis` 目录中的文件）
#[pyfunction]
pub fn basis_entries() -> Vec<BasisEntry> {
    rswfn_api::rsbse::basis_entries()
        .into_iter()
        .map(|core| BasisEntry { core })
        .collect()
}

/// 内置基组名（按字母序）
#[pyfunction]
pub fn builtin_names() -> Vec<String> {
    rswfn_api::rsbse::builtin_names()
}

/// 初始化基组目录：创建 `basis/`，并在首次创建时导出内置基组
#[pyfunction]
pub fn init() -> Option<PathBuf> {
    rswfn_api::rsbse::init()
}

pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "rsbse")?;
    m.add_class::<BasisEntry>()?;
    m.add_function(wrap_pyfunction!(from_file, &m)?)?;
    m.add_function(wrap_pyfunction!(from_name, &m)?)?;
    m.add_function(wrap_pyfunction!(from_text, &m)?)?;
    m.add_function(wrap_pyfunction!(read_basis, &m)?)?;
    m.add_function(wrap_pyfunction!(supported_names, &m)?)?;
    m.add_function(wrap_pyfunction!(basis_dir, &m)?)?;
    m.add_function(wrap_pyfunction!(basis_entries, &m)?)?;
    m.add_function(wrap_pyfunction!(builtin_names, &m)?)?;
    m.add_function(wrap_pyfunction!(init, &m)?)?;
    m.add("BASIS_EXT", rswfn_api::rsbse::BASIS_EXT)?;
    parent_module.add_submodule(&m)
}
