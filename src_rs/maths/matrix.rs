use pyo3::prelude::*;
use rswfn_api;

/// 计算矩阵的逐元素乘积（Hadamard 积）
///
/// ## 参数
/// - `matc`: 第一个矩阵
/// - `mats`: 第二个矩阵
///
/// ## 返回
/// 返回两个矩阵逐元素相乘的结果
#[pyfunction]
pub fn ele_mat(matc: Vec<Vec<f64>>, mats: Vec<Vec<f64>>) -> PyResult<Vec<Vec<f64>>> {
    Ok(rswfn_api::matrix::ele_mat(&matc, &mats))
}

pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "matrix")?; // 为当前的rs文件创建一个子模块
    m.add_function(wrap_pyfunction!(ele_mat, &m)?)?; // 添加这个rs文件中的函数到子模块中
    parent_module.add_submodule(&m) // 将子模块添加到父模块中
}
