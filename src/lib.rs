use pyo3::prelude::*;

mod stage1;

/// Native components of the Mango ChIA-PET pipeline.
#[pymodule]
mod _core {
    #[pymodule_export]
    use super::stage1::parse_fastq;
}
