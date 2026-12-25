use pyo3::prelude::*;

pub mod aromacity;
pub mod energy;
pub mod multipole;
pub mod population;
pub mod variants;

pub fn register_module(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent_module.py(), "moleprop")?;
    population::register_module(&m)?;
    aromacity::register_module(&m)?;
    multipole::register_module(&m)?;
    energy::register_module(&m)?;
    variants::register_module(&m)?;
    parent_module.add_submodule(&m)
}

#[pymodule]
pub mod moleprop {
    #[pymodule_export]
    use super::aromacity::aromacity;
    #[pymodule_export]
    use super::multipole::multipole;
    #[pymodule_export]
    use super::population::population;
    #[pymodule_export]
    use super::variants::variants;
}
