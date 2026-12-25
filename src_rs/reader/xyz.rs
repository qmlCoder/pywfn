#![allow(non_snake_case)]

use pyo3::prelude::*;
use rswfn_api;

use crate::base::{Atoms, Basis, Coefs};
use rswfn_api::reader::Reader;

#[pyclass]
pub struct XyzReader {
    core: rswfn_api::reader::XyzReader,
}

#[pymethods]
impl XyzReader {
    /// 创建一个新的 XyzReader 实例
    ///
    /// ## 参数
    /// - `path`: .xyz 文件的路径
    ///
    /// ## 返回
    /// 返回一个 XyzReader 对象
    #[new]
    pub fn new(path: String) -> PyResult<Self> {
        let reader = Self {
            core: rswfn_api::reader::XyzReader::new(&path),
        };
        Ok(reader)
    }

    /// 读取分子中的原子信息
    ///
    /// ## 返回
    /// 返回 `Atoms` 对象，包含原子符号、坐标等信息
    pub fn get_atoms(&self) -> Atoms {
        let atoms = self.core.get_atoms();
        Atoms { core: atoms }
    }

    /// 读取基组信息
    ///
    /// ## 返回
    /// 返回 `Basis` 对象，包含基函数、收缩系数等信息
    pub fn get_basis(&self) -> Option<Basis> {
        let basis = self.core.get_basis();
        if let Some(basis) = basis {
            Some(Basis { core: basis })
        } else {
            None
        }
    }

    /// 读取分子轨道系数
    ///
    /// ## 返回
    /// 返回 `Coefs` 对象，包含分子轨道系数矩阵
    pub fn get_coefs(&self) -> Option<Coefs> {
        let coefs = self.core.get_coefs();
        if let Some(coefs) = coefs {
            Some(Coefs { core: coefs })
        } else {
            None
        }
    }

    /// 读取所有几何结构（支持多个构象）
    ///
    /// ## 返回
    /// 返回 `Atoms` 对象列表，每个元素对应文件中的一个结构
    pub fn read_geomes(&self) -> Vec<Atoms> {
        self.core
            .read_geomes()
            .iter()
            .map(|atoms| Atoms {
                core: atoms.clone(),
            })
            .collect()
    }
}
