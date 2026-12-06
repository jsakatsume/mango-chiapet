use pyo3::prelude::*;

mod bedpe;
mod linkers;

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
    use pyo3::prelude::*;

    #[pymodule_export]
    use super::bedpe::build_and_deduplicate_bedpe;
    #[pymodule_export]
    use super::linkers::classify_and_trim_fastq;

    #[pymodule_init]
    fn init(module: &Bound<'_, PyModule>) -> PyResult<()> {
        module.add("parse_fastq", module.getattr("classify_and_trim_fastq")?)?;
        module.add(
            "build_bedpe",
            module.getattr("build_and_deduplicate_bedpe")?,
        )
    }
}
