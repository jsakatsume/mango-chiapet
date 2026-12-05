use pyo3::prelude::*;
use std::collections::{HashMap, HashSet};
use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::rc::Rc;

struct Alignment {
    chrom: Rc<str>,
    start: i64,
    end: i64,
    strand: char,
}

impl Alignment {
    fn sort_key(&self) -> (bool, &str, i64) {
        (self.chrom.as_ref() == "*", &self.chrom, self.start)
    }
}

// Keep only the SAM fields used by Mango. Many millions of R1 records can
// share the same chromosome string.
fn read_sam(
    path: &Path,
    chromosomes: &mut HashSet<Rc<str>>,
    mut visit: impl FnMut(&[u8], Alignment) -> io::Result<()>,
) -> io::Result<()> {
    let mut reader = BufReader::new(File::open(path)?);
    let mut line = String::new();
    let mut number = 0u64;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            return Ok(());
        }
        number += 1;
        let mut columns = line.trim_end_matches(['\r', '\n']).split('\t');
        let [name, flags, chrom, pos] = std::array::from_fn(|_| columns.next().unwrap_or_default());
        let Some(seq) = columns.nth(5) else { continue };
        let invalid = |field| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{}:{number}: invalid SAM {field}", path.display()),
            )
        };
        let flags: u16 = flags.parse().map_err(|_| invalid("FLAG"))?;
        let pos: u32 = pos.parse().map_err(|_| invalid("POS"))?;
        let start = i64::from(pos) - 1;
        let chrom = match chromosomes.get(chrom) {
            Some(value) => Rc::clone(value),
            None => {
                let value = Rc::<str>::from(chrom);
                chromosomes.insert(Rc::clone(&value));
                value
            }
        };
        let alignment = Alignment {
            chrom,
            start,
            end: start + seq.len() as i64,
            strand: if flags & 0x10 == 0 { '+' } else { '-' },
        };
        visit(crate::normalise_qname(name.as_bytes()), alignment)?;
    }
}

// Buffer by bin and open its scratch file only for each batch of writes.
// The number of contigs does not determine the number of open files.
struct Bin {
    path: PathBuf,
    pending: Vec<u8>,
}

impl Bin {
    fn flush(&mut self) -> io::Result<()> {
        if !self.pending.is_empty() {
            OpenOptions::new()
                .create(true)
                .append(true)
                .open(&self.path)?
                .write_all(&self.pending)?;
            self.pending.clear();
        }
        Ok(())
    }
}

fn pair_sams(sam1: &Path, sam2: &Path, dir: &Path) -> io::Result<Vec<Bin>> {
    let mut chromosomes = HashSet::new();
    let duplicate_name = |mate: &str, name: &[u8]| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "duplicate normalised read name in {mate}: {}",
                String::from_utf8_lossy(name)
            ),
        )
    };
    // Some holds the pending R1 alignment. None records a name already seen in R2.
    let mut mates = HashMap::new();
    read_sam(sam1, &mut chromosomes, |name, alignment| {
        if mates
            .insert(Box::<[u8]>::from(name), Some(alignment))
            .is_some()
        {
            return Err(duplicate_name("R1", name));
        }
        Ok(())
    })?;

    let mut raw = BufWriter::new(File::create(dir.join("raw.bedpe"))?);
    let mut bins = Vec::<Bin>::new();
    let mut bin_ids = HashMap::new();
    let mut row = Vec::new();
    read_sam(sam2, &mut chromosomes, |name, right| {
        let Some(pending) = mates.get_mut(name) else {
            mates.insert(Box::<[u8]>::from(name), None);
            return Ok(());
        };
        let left = pending.take().ok_or_else(|| duplicate_name("R2", name))?;
        if left.chrom.as_ref() == "*" && right.chrom.as_ref() == "*" {
            return Ok(());
        }
        // Mapped ends come first. Ties in chromosome and start keep R1 first.
        let (a, b) = if left.sort_key() > right.sort_key() {
            (&right, &left)
        } else {
            (&left, &right)
        };
        row.clear();
        write!(
            row,
            "{}\t{}\t{}\t{}\t{}\t{}\t",
            a.chrom, a.start, a.end, b.chrom, b.start, b.end
        )?;
        row.write_all(name)?;
        writeln!(row, "\t.\t{}\t{}", a.strand, b.strand)?;
        raw.write_all(&row)?;

        let key = (Rc::clone(&a.chrom), a.start / 10_000_000);
        let idx = *bin_ids.entry(key).or_insert_with(|| {
            let idx = bins.len();
            bins.push(Bin {
                path: dir.join(format!("bin-{idx}")),
                pending: Vec::new(),
            });
            idx
        });
        let bin = &mut bins[idx];
        bin.pending.extend_from_slice(&row);
        if bin.pending.len() >= 64 * 1024 {
            bin.flush()?;
        }
        Ok(())
    })?;
    raw.flush()?;
    Ok(bins)
}

/// Join Stage 2 SAMs in an empty staging directory and return the five PET counts.
#[pyfunction]
pub fn build_and_deduplicate_bedpe(
    py: Python<'_>,
    sam1: PathBuf,
    sam2: PathBuf,
    directory: PathBuf,
) -> io::Result<(u64, u64, u64, u64, u64)> {
    py.detach(move || {
        let bins = pair_sams(&sam1, &sam2, &directory)?;
        let mut unique = BufWriter::new(File::create(directory.join("unique.bedpe"))?);
        let (mut duplicates, mut inter, mut intra) = (0, 0, 0);
        for mut bin in bins {
            bin.flush()?;
            let reader = BufReader::new(File::open(&bin.path)?);
            let mut seen = HashSet::new();
            for line in reader.lines() {
                let line = line?;
                let mut columns = line.split('\t');
                // Every row here was generated by pair_sams.
                let [chrom1, pos1, _, chrom2, pos2] =
                    std::array::from_fn(|_| columns.next().unwrap());
                let key = (
                    pos1.parse::<i64>().unwrap(),
                    Box::<str>::from(chrom2),
                    pos2.parse::<i64>().unwrap(),
                );
                if seen.insert(key) {
                    writeln!(unique, "{line}")?;
                    if chrom1 == chrom2 {
                        intra += 1
                    } else {
                        inter += 1
                    }
                } else {
                    duplicates += 1;
                }
            }
            std::fs::remove_file(bin.path)?;
        }
        unique.flush()?;
        let kept = inter + intra;
        Ok((duplicates + kept, duplicates, inter, intra, kept))
    })
}
