use flate2::read::MultiGzDecoder;
use memchr::memmem::Finder;
use pyo3::prelude::*;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

fn open_fastq(path: &Path) -> io::Result<BufReader<Box<dyn Read>>> {
    let file = File::open(path)
        .map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?;
    if file.metadata()?.len() == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Empty FASTQ input: {}", path.display()),
        ));
    }
    let reader: Box<dyn Read> = if path.extension().is_some_and(|ext| ext == "gz") {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    Ok(BufReader::new(reader))
}

fn read_line(reader: &mut dyn BufRead, line: &mut Vec<u8>) -> io::Result<bool> {
    line.clear();
    let present = reader.read_until(b'\n', line)? > 0;
    if line.last() == Some(&b'\n') {
        line.pop();
    }
    Ok(present)
}

#[derive(Default)]
struct Record {
    header: Vec<u8>,
    sequence: Vec<u8>,
    separator: Vec<u8>,
    quality: Vec<u8>,
}

impl Record {
    fn read(&mut self, reader: &mut dyn BufRead, mate: &str, pet: u64) -> io::Result<bool> {
        if !read_line(reader, &mut self.header)? {
            return Ok(false);
        }
        for field in [&mut self.sequence, &mut self.separator, &mut self.quality] {
            if !read_line(reader, field)? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("Truncated FASTQ record in {mate} at PET {pet}"),
                ));
            }
        }
        if !self.header.starts_with(b"@")
            || !self.separator.starts_with(b"+")
            || self.sequence.len() != self.quality.len()
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid FASTQ record in {mate} at PET {pet}"),
            ));
        }
        Ok(true)
    }

    fn id(&self) -> &[u8] {
        let id = self
            .header
            .split(|&byte| byte == b' ' || byte == b'#')
            .next()
            .unwrap_or_default();
        match id {
            [name @ .., b'/', b'0'..=b'9'] => name,
            _ => id,
        }
    }

    fn write_trimmed(&self, out: &mut impl Write, length: usize) -> io::Result<()> {
        for line in [
            &self.header[..],
            &self.sequence[..length],
            &self.separator,
            &self.quality[..length],
        ] {
            out.write_all(line)?;
            out.write_all(b"\n")?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
enum Linker {
    A,
    B,
    Both,
    Missing,
}

fn find_linker(sequence: &[u8], a: &Finder<'_>, b: Option<&Finder<'_>>) -> (Linker, usize) {
    match (a.find(sequence), b.and_then(|finder| finder.find(sequence))) {
        (Some(x), None) => (Linker::A, x),
        (None, Some(y)) => (Linker::B, y),
        (Some(x), Some(y)) => (Linker::Both, x.min(y)),
        (None, None) => (Linker::Missing, sequence.len()),
    }
}

/// Stream each input pair into a caller-owned staging directory and return pre-filter counts.
#[pyfunction]
#[pyo3(signature = (inputs, directory, linker_a, linker_b, length_bounds, keep_empty))]
pub fn parse_fastq(
    py: Python<'_>,
    inputs: Vec<(PathBuf, PathBuf)>,
    directory: PathBuf,
    linker_a: String,
    linker_b: Option<String>,
    length_bounds: (usize, usize),
    keep_empty: bool,
) -> io::Result<(u64, u64, u64, u64)> {
    py.detach(move || {
        let a = Finder::new(linker_a.as_bytes());
        let b = linker_b.as_ref().map(|s| Finder::new(s.as_bytes()));
        let (min_length, max_length) = length_bounds;
        let lengths = min_length..=max_length;
        let writer = |name| File::create(directory.join(name)).map(BufWriter::new);
        let mut same = [writer("1.same.fastq")?, writer("2.same.fastq")?];
        let mut chim = [writer("1.chim.fastq")?, writer("2.chim.fastq")?];
        let (mut total, mut same_count, mut chim_count) = (0, 0, 0);
        let (mut left, mut right) = (Record::default(), Record::default());

        for (r1, r2) in inputs {
            let (mut one, mut two) = (open_fastq(&r1)?, open_fastq(&r2)?);
            loop {
                let pet = total + 1;
                let count_mismatch = || {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTQ pair count mismatch at PET {pet}: {} / {}",
                            r1.display(),
                            r2.display()
                        ),
                    )
                };
                if !left.read(&mut one, "R1", pet)? {
                    // The reference permits trailing empty lines in R2 once R1 ends.
                    while read_line(&mut two, &mut right.header)? {
                        if !right.header.is_empty() {
                            return Err(count_mismatch());
                        }
                    }
                    break;
                }
                if !right.read(&mut two, "R2", pet)? {
                    return Err(count_mismatch());
                }
                if left.id() != right.id() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTQ read-pair ID mismatch at PET {pet}: {} vs {}",
                            String::from_utf8_lossy(left.id()),
                            String::from_utf8_lossy(right.id())
                        ),
                    ));
                }
                total = pet;
                let (left_linker, len1) = find_linker(&left.sequence, &a, b.as_ref());
                let (right_linker, len2) = find_linker(&right.sequence, &a, b.as_ref());
                use Linker::*;
                let (count, output) = match (left_linker, right_linker) {
                    (A, A) | (B, B) => (&mut same_count, &mut same),
                    (A, B) | (B, A) => (&mut chim_count, &mut chim),
                    (Missing, A | B) | (A | B, Missing) if keep_empty => {
                        (&mut same_count, &mut same)
                    }
                    _ => continue,
                };
                *count += 1;
                if lengths.contains(&len1) && lengths.contains(&len2) {
                    left.write_trimmed(&mut output[0], len1)?;
                    right.write_trimmed(&mut output[1], len2)?;
                }
            }
        }
        for writer in same.iter_mut().chain(&mut chim) {
            writer.flush()?;
        }
        Ok((
            total,
            same_count,
            chim_count,
            total - same_count - chim_count,
        ))
    })
}
