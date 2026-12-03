use pyo3::prelude::*;

mod stage1;
mod stage3;

fn normalise_qname(raw: &[u8]) -> &[u8] {
    let word = raw
        .split(|&b| b == b' ')
        .find(|s| !s.is_empty())
        .unwrap_or_default();
    let id = word
        .split(|&b| b == b'#')
        .find(|s| !s.is_empty())
        .unwrap_or_default();
    match id {
        [name @ .., b'/', b'0'..=b'9'] => name,
        _ => id,
    }
}

/// Native components of the Mango ChIA-PET pipeline.
#[pymodule]
mod _core {
    #[pymodule_export]
    use super::stage1::parse_fastq;
    #[pymodule_export]
    use super::stage3::build_bedpe;
}
