//! FASTQ input: plain or gzip (including concatenated members), several files read as one stream,
//! decoded on a background thread and delivered as batches of whole records.

use anyhow::{anyhow, bail, Context, Result};
use crossbeam_channel::{bounded, Receiver};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

/// A batch of records stored back to back in one buffer.
#[derive(Default)]
pub struct Batch {
    buf: Vec<u8>,
    /// start of header, sequence and quality, and the end of quality (line ends excluded)
    recs: Vec<[usize; 6]>,
}

impl Batch {
    pub fn len(&self) -> usize {
        self.recs.len()
    }
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }
    /// Header without the leading `@`.
    pub fn header(&self, i: usize) -> &[u8] {
        let r = &self.recs[i];
        &self.buf[r[0] + 1..r[1]]
    }
    pub fn seq(&self, i: usize) -> &[u8] {
        let r = &self.recs[i];
        &self.buf[r[2]..r[3]]
    }
    pub fn qual(&self, i: usize) -> &[u8] {
        let r = &self.recs[i];
        &self.buf[r[4]..r[5]]
    }
}

/// Open a file, transparently decompressing gzip (recognised by content, not by name).
pub fn open(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let mut file = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut magic = [0u8; 2];
    let mut n = 0;
    while n < 2 {
        match file.read(&mut magic[n..]).with_context(|| format!("cannot read {}", path.display()))? {
            0 => break,
            k => n += k,
        }
    }
    let head = std::io::Cursor::new(magic[..n].to_vec());
    let raw = BufReader::with_capacity(1 << 20, head.chain(file));
    Ok(if n == 2 && magic == [0x1f, 0x8b] {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(raw)))
    } else {
        Box::new(raw)
    })
}

/// Like [`open`], for tables and FASTA files: without the byte-order mark that Excel puts in front of a text.
pub fn open_text(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let mut file = open(path)?;
    let mut start = vec![];
    file.by_ref().take(3).read_to_end(&mut start).with_context(|| format!("cannot read {}", path.display()))?;
    if start == b"\xef\xbb\xbf" {
        start.clear();
    }
    Ok(Box::new(std::io::Cursor::new(start).chain(file)))
}

fn line(src: &mut dyn BufRead, buf: &mut Vec<u8>) -> std::io::Result<Option<(usize, usize)>> {
    let start = buf.len();
    if src.read_until(b'\n', buf)? == 0 {
        return Ok(None);
    }
    let mut end = buf.len();
    while end > start && matches!(buf[end - 1], b'\n' | b'\r') {
        end -= 1;
    }
    Ok(Some((start, end)))
}

struct Source {
    path: PathBuf,
    reader: Box<dyn BufRead + Send>,
    records: u64,
}

impl Source {
    fn open(path: &Path) -> Result<Self> {
        Ok(Self { path: path.to_path_buf(), reader: open(path)?, records: 0 })
    }

    /// Append one record to the batch; `false` at end of file.
    fn next_into(&mut self, b: &mut Batch) -> Result<bool> {
        let at = |s: &Self| format!("{}, record {}", s.path.display(), s.records + 1);
        let io = |s: &Self, e: std::io::Error| anyhow!("{}: {e} (truncated or corrupt file?)", at(s));
        let head = match line(&mut *self.reader, &mut b.buf) {
            Ok(Some(h)) => h,
            Ok(None) => return Ok(false),
            Err(e) => return Err(io(self, e)),
        };
        if head.0 == head.1 {
            // tolerate blank lines at the end of the file, nowhere else
            loop {
                match line(&mut *self.reader, &mut b.buf) {
                    Ok(None) => return Ok(false),
                    Ok(Some((s, e))) if s == e => continue,
                    Ok(Some(_)) => bail!("{}: blank line inside the file", at(self)),
                    Err(e) => return Err(io(self, e)),
                }
            }
        }
        let mut rest = [(0usize, 0usize); 3];
        for r in &mut rest {
            *r = match line(&mut *self.reader, &mut b.buf) {
                Ok(Some(l)) => l,
                Ok(None) => bail!("{}: file ends inside a record", at(self)),
                Err(e) => return Err(io(self, e)),
            };
        }
        let [seq, plus, qual] = rest;
        if b.buf[head.0] != b'@' || b.buf.get(plus.0) != Some(&b'+') {
            bail!("{}: not a FASTQ record", at(self));
        }
        if seq.1 - seq.0 != qual.1 - qual.0 {
            bail!("{}: sequence and quality differ in length", at(self));
        }
        b.recs.push([head.0, head.1, seq.0, seq.1, qual.0, qual.1]);
        self.records += 1;
        Ok(true)
    }
}

/// Reads a list of files, in order, as one stream of fixed-size batches.
pub struct Reader {
    rx: Receiver<Result<Batch>>,
}

impl Reader {
    /// Every batch has `batch_records` records except the last.
    pub fn new(paths: Vec<PathBuf>, batch_records: usize, queue: usize) -> Self {
        let (tx, rx) = bounded(queue);
        std::thread::spawn(move || {
            let mut batch = Batch::default();
            for path in &paths {
                let mut src = match Source::open(path) {
                    Ok(s) => s,
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        return;
                    }
                };
                loop {
                    match src.next_into(&mut batch) {
                        Ok(true) if batch.len() == batch_records => {
                            let next = Batch {
                                buf: Vec::with_capacity(batch.buf.len() + batch.buf.len() / 8),
                                recs: Vec::with_capacity(batch_records),
                            };
                            if tx.send(Ok(std::mem::replace(&mut batch, next))).is_err() {
                                return; // the consumer stopped early
                            }
                        }
                        Ok(true) => {}
                        Ok(false) if src.records == 0 => {
                            let _ = tx.send(Err(anyhow!("no reads in {}", path.display())));
                            return;
                        }
                        Ok(false) => break,
                        Err(e) => {
                            let _ = tx.send(Err(e));
                            return;
                        }
                    }
                }
            }
            if !batch.is_empty() {
                let _ = tx.send(Ok(batch));
            }
        });
        Self { rx }
    }

    pub fn next_batch(&mut self) -> Result<Option<Batch>> {
        match self.rx.recv() {
            Ok(b) => b.map(Some),
            Err(_) => Ok(None),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;

    fn collect(paths: Vec<PathBuf>, n: usize) -> Result<Vec<(String, String, String)>> {
        let mut r = Reader::new(paths, n, 2);
        let mut out = vec![];
        let s = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();
        while let Some(b) = r.next_batch()? {
            for i in 0..b.len() {
                out.push((s(b.header(i)), s(b.seq(i)), s(b.qual(i))));
            }
        }
        Ok(out)
    }

    fn file(name: &str, bytes: &[u8]) -> PathBuf {
        let p = std::env::temp_dir().join(format!("mpra_fastq_{}_{name}", std::process::id()));
        std::fs::write(&p, bytes).unwrap();
        p
    }

    fn gz(text: &str) -> Vec<u8> {
        let mut e = GzEncoder::new(vec![], Compression::fast());
        e.write_all(text.as_bytes()).unwrap();
        e.finish().unwrap()
    }

    #[test]
    fn plain_gzip_multimember_and_crlf_agree() {
        let (a, b) = ("@r1 1:N:0:X\nACGT\n+\nIIII\n", "@r2\nGG\n+r2\nI#\n");
        let plain = collect(vec![file("a.fq", a.as_bytes()), file("b.fq", b.as_bytes())], 1).unwrap();
        let multi = collect(vec![file("m.gz", &[gz(a), gz(b)].concat())], 10).unwrap();
        let crlf = collect(vec![file("c.fq", (a.to_owned() + b).replace('\n', "\r\n").as_bytes())], 10).unwrap();
        assert_eq!(plain, multi);
        assert_eq!(plain, crlf);
        assert_eq!(plain[0], ("r1 1:N:0:X".into(), "ACGT".into(), "IIII".into()));
    }

    #[test]
    fn damaged_input_is_an_error_not_a_short_result() {
        for (name, bytes) in [
            ("cut.fq", b"@r1\nACGT\n+\n".to_vec()),
            ("len.fq", b"@r1\nACGT\n+\nII\n".to_vec()),
            ("nofq.fq", b">r1\nACGT\n>r2\nACGT\n".to_vec()),
            ("cut.gz", {
                let mut g = gz(&"@r1\nACGT\n+\nIIII\n".repeat(500));
                g.truncate(g.len() - 12);
                g
            }),
        ] {
            assert!(collect(vec![file(name, &bytes)], 100).is_err(), "{name} was accepted");
        }
        assert!(collect(vec![PathBuf::from("/nonexistent.fq")], 1).is_err());
    }
}
