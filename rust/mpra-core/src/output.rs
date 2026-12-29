//! Text output, optionally gzipped in parallel, that only appears under its final name when complete.

use anyhow::{Context, Result};
use flate2::{write::GzEncoder, Compression};
use rayon::prelude::*;
use std::fs::File;
use std::hash::{BuildHasher, RandomState};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

pub struct TextOut {
    writer: BufWriter<File>,
    gzip: bool,
    wrote_any: bool,
    finished: bool,
    partial: PathBuf,
    path: PathBuf,
}

impl TextOut {
    /// Output is gzipped when `path` ends in `.gz`. Until it is complete it has a name of its own: a workflow on a busy
    /// cluster may start a task twice in the same directory.
    pub fn create(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let gzip = path.extension().is_some_and(|e| e == "gz");
        let name = path.file_name().context("output path has no file name")?.to_string_lossy();
        let own = RandomState::new().hash_one(std::process::id()); // differs between processes, also of the same number
        let partial = path.with_file_name(format!(".{name}.{own:016x}.partial"));
        let file = File::create(&partial).with_context(|| format!("cannot create {}", partial.display()))?;
        Ok(Self {
            writer: BufWriter::with_capacity(1 << 20, file),
            gzip,
            wrote_any: false,
            finished: false,
            partial,
            path,
        })
    }

    /// Write chunks in order. Each becomes its own gzip member, so compression runs in parallel;
    /// concatenated members are one valid gzip stream.
    pub fn write_chunks(&mut self, chunks: Vec<Vec<u8>>) -> Result<()> {
        if self.gzip {
            let packed: Vec<Vec<u8>> = chunks
                .into_par_iter()
                .filter(|c| !c.is_empty())
                .map(|c| {
                    let mut enc = GzEncoder::new(Vec::with_capacity(c.len() / 3), Compression::new(5));
                    enc.write_all(&c)?;
                    enc.finish()
                })
                .collect::<std::io::Result<_>>()?;
            for p in packed {
                self.writer.write_all(&p)?;
                self.wrote_any = true;
            }
        } else {
            for c in chunks {
                if !c.is_empty() {
                    self.writer.write_all(&c)?;
                    self.wrote_any = true;
                }
            }
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        if self.gzip && !self.wrote_any {
            let empty = GzEncoder::new(Vec::new(), Compression::new(5)).finish()?;
            self.writer.write_all(&empty)?;
        }
        self.writer.flush()?;
        std::fs::rename(&self.partial, &self.path)
            .with_context(|| format!("cannot move output into place: {}", self.path.display()))?;
        self.finished = true;
        Ok(())
    }
}

impl Drop for TextOut {
    fn drop(&mut self) {
        if !self.finished {
            let _ = std::fs::remove_file(&self.partial);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fastq;
    use std::io::Read;

    #[test]
    fn empty_gzip_is_valid_and_aborted_partial_is_removed() {
        let base = std::env::temp_dir().join(format!("mpra_textout_{}", std::process::id()));
        let gz = base.with_extension("tsv.gz");
        let out = TextOut::create(&gz).unwrap();
        out.finish().unwrap();
        let mut content = String::new();
        fastq::open(&gz).unwrap().read_to_string(&mut content).unwrap();
        assert!(content.is_empty());
        assert!(std::fs::metadata(&gz).unwrap().len() > 0);
        let _ = std::fs::remove_file(&gz);

        let aborted = base.with_extension("aborted.tsv");
        let partial = {
            let out = TextOut::create(&aborted).unwrap();
            let p = out.partial.clone();
            assert!(p.exists());
            p
        };
        assert!(!partial.exists());
        assert!(!aborted.exists());
    }
}
