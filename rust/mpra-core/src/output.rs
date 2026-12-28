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
        Ok(Self { writer: BufWriter::with_capacity(1 << 20, file), gzip, partial, path })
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
            }
        } else {
            for c in chunks {
                self.writer.write_all(&c)?;
            }
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        self.writer.flush()?;
        std::fs::rename(&self.partial, &self.path)
            .with_context(|| format!("cannot move output into place: {}", self.path.display()))
    }
}
