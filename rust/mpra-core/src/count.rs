//! Barcode counting in two steps.
//!
//! [`count_barcodes`] reduces the FASTQ files of one replicate to a sorted table of barcode counts.
//! [`compile_counts`] joins those tables with the barcode-oligo dictionary and writes every count
//! table. Reads are never held in memory: the first step holds the distinct barcodes, the second the
//! dictionary.
//!
//! Both divide the data into shards by the first five bases of the barcode. Shards are in barcode
//! order, so each can be sorted, joined and formatted on its own thread, and the pieces written one
//! after the other are a sorted file that does not depend on the number of threads.

use crate::barcode::BarcodeKey;
use crate::contradicted::{contradicted, Barcodes, Contradicted, PLASMID_READS};
use crate::fastq;
use crate::output::TextOut;
use anyhow::{anyhow, bail, ensure, Context, Result};
use crossbeam_channel::{bounded, Receiver, Sender};
use hashbrown::{HashMap, HashTable};
use memchr::{memchr, memchr_iter};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::io::{BufRead, Read};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

const SHARD_BITS: u32 = 15; // five bases of three bits
const SHARDS: usize = 1 << SHARD_BITS;
/// Shards joined and written together: all that share their first two bases.
const WINDOW: usize = 1 << 9;

/// Barcodes and their counts.
type Rows<K> = Vec<(K, u64)>;
type Table<K> = HashTable<(K, u64)>;

fn with_threads<T: Send>(threads: usize, work: impl FnOnce() -> Result<T> + Send) -> Result<T> {
    // 0 means every CPU available to this process
    rayon::ThreadPoolBuilder::new().num_threads(threads).build()?.install(work)
}

fn push_number(out: &mut Vec<u8>, mut n: u64) {
    let mut digits = [0u8; 20];
    let mut at = digits.len();
    loop {
        at -= 1;
        digits[at] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    out.extend_from_slice(&digits[at..]);
}

fn parse_barcode<K: BarcodeKey>(text: &[u8]) -> Result<K> {
    let shown = || String::from_utf8_lossy(text);
    ensure!(text.iter().all(|b| b"ACGTN".contains(b)), "'{}' is not a barcode", shown());
    let (length, longest) = (text.len(), K::MAX_LEN); // K was chosen for the first barcode of the dictionary
    ensure!(length <= longest, "barcode '{}' has {length} bases; the dictionary starts with shorter ones", shown());
    Ok(K::pack(text))
}

// --- step 1: FASTQ to barcode counts --------------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BarcodeRequest {
    pub fastqs: Vec<PathBuf>,
    pub output: PathBuf,
    /// 2: the read starts with the barcode; 1: the reverse complement of the read ends with it
    pub orientation: u8,
    /// bases sequenced before the barcode
    pub offset: usize,
    pub length: usize,
    pub threads: usize,
}

#[derive(Serialize, Debug, PartialEq)]
pub struct BarcodeSummary {
    pub reads: u64,
    /// reads that end inside the barcode; they are counted under the bases they have
    pub short_reads: u64,
    pub distinct_barcodes: u64,
}

/// Count the barcodes of one replicate and write them, sorted, as `barcode<TAB>count`.
pub fn count_barcodes(request: &BarcodeRequest) -> Result<BarcodeSummary> {
    ensure!(!request.fastqs.is_empty(), "no FASTQ files given");
    ensure!(matches!(request.orientation, 1 | 2), "barcode orientation is 1 or 2, not {}", request.orientation);
    let longest = <u128 as BarcodeKey>::MAX_LEN;
    ensure!((1..=longest).contains(&request.length), "barcode length is 1 to {longest}, not {}", request.length);
    with_threads(request.threads, || {
        if request.length <= <u64 as BarcodeKey>::MAX_LEN {
            count_reads::<u64>(request)
        } else {
            count_reads::<u128>(request)
        }
    })
}

/// The bases of the barcode, in the orientation of the dictionary.
fn read_barcode<'a>(read: &'a [u8], request: &BarcodeRequest, reversed: &'a mut Vec<u8>) -> &'a [u8] {
    let start = request.offset.min(read.len());
    let end = (request.offset + request.length).min(read.len());
    if request.orientation == 2 {
        return &read[start..end];
    }
    reversed.clear();
    reversed.extend(read[start..end].iter().rev().map(|base| match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }));
    reversed
}

fn count_reads<K: BarcodeKey>(request: &BarcodeRequest) -> Result<BarcodeSummary> {
    let shards: Vec<Mutex<Table<K>>> = (0..SHARDS).map(|_| Mutex::default()).collect();
    // as many files at once as there are threads; each file also has a thread that decompresses it
    let files = request.fastqs.par_iter().with_max_len(1);
    let totals: Vec<(u64, u64)> = files.map(|path| count_file(path, request, &shards)).collect::<Result<_>>()?;
    let reads = totals.iter().map(|t| t.0).sum();
    let short_reads = totals.iter().map(|t| t.1).sum();

    let mut shards: Vec<Table<K>> = shards.into_iter().map(|s| s.into_inner().unwrap()).collect();
    shards.retain(|shard| !shard.is_empty());
    let distinct_barcodes = shards.iter().map(|s| s.len() as u64).sum();
    let mut out = TextOut::create(&request.output)?;
    for window in shards.chunks_mut(4 * rayon::current_num_threads()) {
        let text = window.par_iter_mut().map(|shard| sorted_text(std::mem::take(shard))).collect();
        out.write_chunks(text)?;
    }
    out.finish()?;
    Ok(BarcodeSummary { reads, short_reads, distinct_barcodes })
}

/// Returns the number of reads and of short reads.
fn count_file<K: BarcodeKey>(path: &Path, request: &BarcodeRequest, shards: &[Mutex<Table<K>>]) -> Result<(u64, u64)> {
    // Barcodes are collected per shard, so that a table is locked and brought into the CPU cache once
    // for many of them.
    const PENDING: usize = 512;
    let add = |shard: usize, barcodes: &mut Vec<K>| {
        let mut table = shards[shard].lock().unwrap();
        for key in barcodes.drain(..) {
            let row = table.entry(key.mix(), |row| row.0 == key, |row| row.0.mix());
            row.or_insert((key, 0)).into_mut().1 += 1;
        }
    };
    let mut pending: Vec<Vec<K>> = vec![vec![]; SHARDS];
    let mut reversed = vec![];
    let (mut reads, mut short_reads) = (0, 0);
    let mut reader = fastq::Reader::new(vec![path.to_path_buf()], 8192, 8);
    while let Some(batch) = reader.next_batch()? {
        reads += batch.len() as u64;
        for i in 0..batch.len() {
            let barcode = read_barcode(batch.seq(i), request, &mut reversed);
            short_reads += u64::from(barcode.len() < request.length);
            let key = K::pack(barcode);
            let shard = key.prefix(SHARD_BITS);
            pending[shard].push(key);
            if pending[shard].len() == PENDING {
                add(shard, &mut pending[shard]);
            }
        }
    }
    for (shard, barcodes) in pending.iter_mut().enumerate().filter(|(_, b)| !b.is_empty()) {
        add(shard, barcodes);
    }
    Ok((reads, short_reads))
}

fn sorted_text<K: BarcodeKey>(table: Table<K>) -> Vec<u8> {
    let mut rows: Rows<K> = table.into_iter().collect();
    rows.sort_unstable();
    let mut text = Vec::with_capacity(rows.len() * (K::MAX_LEN + 4));
    for (key, count) in rows {
        key.unpack_into(&mut text);
        text.push(b'\t');
        push_number(&mut text, count);
        text.push(b'\n');
    }
    text
}

/// Reads back, shard by shard, a table written by [`count_barcodes`].
struct BarcodeTable<K> {
    path: PathBuf,
    reader: Box<dyn BufRead + Send>,
    line: Vec<u8>,
    line_number: u64,
    next: Option<(K, u64)>,
}

impl<K: BarcodeKey> BarcodeTable<K> {
    fn open(path: &Path) -> Result<Self> {
        let reader = fastq::open(path)?;
        let mut table = Self { path: path.to_path_buf(), reader, line: vec![], line_number: 0, next: None };
        table.advance()?;
        ensure!(table.next.is_some(), "{} is empty", path.display());
        Ok(table)
    }

    fn advance(&mut self) -> Result<()> {
        self.line.clear();
        self.line_number += 1;
        let previous = self.next.take();
        let at = |s: &Self| format!("{}, line {}", s.path.display(), s.line_number);
        if self.reader.read_until(b'\n', &mut self.line).with_context(|| at(self))? == 0 {
            return Ok(());
        }
        let line = self.line.strip_suffix(b"\n").unwrap_or(&self.line);
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let tab = memchr(b'\t', line).with_context(|| format!("{}: expected barcode and count", at(self)))?;
        let key = parse_barcode(&line[..tab]).with_context(|| at(self))?;
        let count = std::str::from_utf8(&line[tab + 1..]).ok().and_then(|n| n.parse().ok()).filter(|&n| n > 0);
        let count = count.with_context(|| format!("{}: the count is not a positive integer", at(self)))?;
        if previous.is_some_and(|(before, _)| before >= key) {
            bail!("{}: barcodes are not in ascending order; write this file with count-barcodes", at(self));
        }
        self.next = Some((key, count));
        Ok(())
    }

    /// The rows not taken yet of all shards before `end`.
    fn take_until(&mut self, end: usize) -> Result<Rows<K>> {
        let mut rows = vec![];
        while let Some(row) = self.next.filter(|row| row.0.prefix(SHARD_BITS) < end) {
            rows.push(row);
            self.advance()?;
        }
        Ok(rows)
    }
}

/// The part of sorted rows that belongs to one shard.
fn of_shard<K: BarcodeKey>(rows: &[(K, u64)], shard: usize) -> &[(K, u64)] {
    let rows = &rows[rows.partition_point(|row| row.0.prefix(SHARD_BITS) < shard)..];
    &rows[..rows.partition_point(|row| row.0.prefix(SHARD_BITS) == shard)]
}

// --- step 2: dictionary and barcode counts to count tables ----------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompileRequest {
    pub dictionary: PathBuf,
    /// largest alignment error rate of a counted barcode
    pub max_error: f64,
    /// in column order
    pub replicates: Vec<Replicate>,
    /// cell types, the plasmid included
    pub cells: Vec<Cell>,
    /// which of them is the plasmid, if there is one
    pub plasmid: Option<usize>,
    /// barcodes, alignments and the counts of all replicates
    pub count_table: PathBuf,
    /// barcodes and the counts of some replicates
    pub cell_tables: Vec<CellTable>,
    /// list every counted barcode in every cell table, also where none of its replicates has it
    pub keep_empty_rows: bool,
    /// reads per oligo and replicate
    pub oligo_counts: PathBuf,
    /// barcodes seen per oligo, in each replicate and in any replicate of each cell type
    pub oligo_barcodes: PathBuf,
    /// one legacy .tag file per replicate, listing each of its barcodes with the dictionary row; or none
    pub tags: Vec<PathBuf>,
    pub threads: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Replicate {
    pub name: String,
    /// written by [`count_barcodes`]
    pub barcodes: PathBuf,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Cell {
    pub name: String,
    /// indices of its replicates
    pub replicates: Vec<usize>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CellTable {
    pub path: PathBuf,
    /// indices of the replicates it shows
    pub columns: Vec<usize>,
}

#[derive(Serialize)]
pub struct CompileSummary {
    pub dictionary_rows: u64,
    /// rows replaced by a later row of the same barcode
    pub duplicate_rows: u64,
    /// barcodes that may enter the count table
    pub countable_barcodes: u64,
    /// barcodes that the dictionary flags as good (0) but `max_error` keeps out
    pub good_above_max_error: u64,
    /// rows of the count table
    pub counted_barcodes: u64,
    pub oligos: u64,
    pub replicates: Vec<ReplicateSummary>,
    /// for each cell type with RNA
    pub contradicted: BTreeMap<String, Contradicted>,
}

#[derive(Serialize)]
pub struct ReplicateSummary {
    pub name: String,
    /// by dictionary flag; "-" are barcodes that are not in the dictionary
    pub flags: BTreeMap<String, Tally>,
    pub counted: Tally,
}

#[derive(Serialize, Clone, Copy, Default, Debug, PartialEq)]
pub struct Tally {
    pub barcodes: u64,
    pub reads: u64,
}

impl Tally {
    fn add(&mut self, barcodes: u64, reads: u64) {
        self.barcodes += barcodes;
        self.reads += reads;
    }
}

/// Join the barcode counts of all replicates with the dictionary and write every count table.
pub fn compile_counts(request: &CompileRequest) -> Result<CompileSummary> {
    ensure!(request.max_error.is_finite() && request.max_error >= 0.0, "max_error must be finite and >= 0");
    let n_reps = request.replicates.len();
    ensure!(n_reps > 0, "no replicates given");
    ensure!(
        request.tags.is_empty() || request.tags.len() == n_reps,
        "tags must be empty or have one path per replicate ({n_reps})"
    );
    for cell in &request.cells {
        for &r in &cell.replicates {
            ensure!(r < n_reps, "cell '{}' references replicate index {r} out of range ({n_reps})", cell.name);
        }
    }
    if let Some(plasmid) = request.plasmid {
        ensure!(plasmid < request.cells.len(), "plasmid index {plasmid} out of range ({})", request.cells.len());
    }
    for table in &request.cell_tables {
        for &r in &table.columns {
            ensure!(
                r < n_reps,
                "cell table '{}' references replicate index {r} out of range ({n_reps})",
                table.path.display()
            );
        }
    }
    let path = request.dictionary.display();
    let mut first = vec![];
    fastq::open(&request.dictionary)?.read_until(b'\n', &mut first).with_context(|| format!("cannot read {path}"))?;
    let length = memchr(b'\t', &first).with_context(|| format!("{path} is empty or not tab-separated"))?;
    with_threads(request.threads, || {
        if length <= <u64 as BarcodeKey>::MAX_LEN {
            compile_with::<u64>(request)
        } else {
            compile_with::<u128>(request)
        }
    })
}

/// A dictionary row.
#[derive(Clone, Copy)]
struct Entry<K> {
    key: K,
    /// where its text starts in [`DictionaryShard::text`]
    text: u32,
    /// 0 = one oligo, 1 = several oligos, 2 = failed alignment
    flag: u8,
    countable: bool,
}

struct DictionaryShard<K> {
    entries: Vec<Entry<K>>,
    /// lines of oligo, error, CIGAR, MD or cs, start:stop; only for rows that some output shows
    text: Vec<u8>,
}

impl<K> Default for DictionaryShard<K> {
    fn default() -> Self {
        Self { entries: vec![], text: vec![] }
    }
}

impl<K: BarcodeKey> DictionaryShard<K> {
    fn append(&mut self, part: Self) -> Result<()> {
        let base = self.text.len();
        ensure!(
            base + part.text.len() <= u32::MAX as usize,
            "the dictionary has over 4 GB of rows whose barcodes start with the same five bases"
        );
        self.entries.extend(part.entries.iter().map(|e| Entry { text: base as u32 + e.text, ..*e }));
        self.text.extend_from_slice(&part.text);
        Ok(())
    }

    /// Sort by barcode. Of several rows for one barcode the last one counts, as in associate_tags.pl;
    /// returns how many were replaced.
    fn sort(&mut self) -> u64 {
        self.entries.sort_by_key(|e| e.key); // stable, so the rows of a barcode stay in file order
        let rows = self.entries.len();
        self.entries.dedup_by(|later, kept| {
            let same = later.key == kept.key;
            if same {
                *kept = *later;
            }
            same
        });
        (rows - self.entries.len()) as u64
    }

    fn text(&self, entry: &Entry<K>) -> &[u8] {
        let text = &self.text[entry.text as usize..];
        &text[..memchr(b'\n', text).expect("every row ends in a newline")]
    }
}

struct Dictionary<K> {
    shards: Vec<DictionaryShard<K>>,
    rows: u64,
    /// alignments are described by cs strings rather than MD strings
    cs: bool,
}

/// Whole lines of a text file.
struct Block {
    first_line: u64,
    text: Vec<u8>,
}

/// Read (and decompress) a text file on a background thread.
fn read_blocks(path: &Path, queue: usize) -> Result<Receiver<Result<Block>>> {
    let source = fastq::open(path)?;
    let path = path.to_path_buf();
    let (send, blocks) = bounded(queue);
    std::thread::spawn(move || {
        if let Err(e) = send_blocks(source, &send) {
            let _ = send.send(Err(anyhow!("{}: {e} (truncated or corrupt file?)", path.display())));
        }
    });
    Ok(blocks)
}

fn send_blocks(mut source: impl BufRead, send: &Sender<Result<Block>>) -> std::io::Result<()> {
    const BLOCK: usize = 4 << 20;
    let mut first_line = 1;
    loop {
        let mut text = Vec::with_capacity(BLOCK + (1 << 16));
        if source.by_ref().take(BLOCK as u64).read_to_end(&mut text)? == 0 {
            return Ok(());
        }
        if !text.ends_with(b"\n") {
            source.read_until(b'\n', &mut text)?;
        }
        if !text.ends_with(b"\n") {
            text.push(b'\n'); // the last line of a file may lack its line end
        }
        let lines = memchr_iter(b'\n', &text).count() as u64;
        if send.send(Ok(Block { first_line, text })).is_err() {
            return Ok(()); // the consumer stopped early
        }
        first_line += lines;
    }
}

struct ParsedBlock<K> {
    shards: HashMap<usize, DictionaryShard<K>>,
    rows: u64,
    cs: bool,
}

fn parse_block<K: BarcodeKey>(block: &Block, request: &CompileRequest) -> Result<ParsedBlock<K>> {
    let mut parsed = ParsedBlock { shards: HashMap::new(), rows: 0, cs: false };
    let mut start = 0;
    for end in memchr_iter(b'\n', &block.text) {
        let line = &block.text[start..end];
        start = end + 1;
        let (mut entry, columns) = parse_row::<K>(line, request.max_error)
            .with_context(|| format!("{}, line {}", request.dictionary.display(), block.first_line + parsed.rows))?;
        parsed.rows += 1;
        let shard = parsed.shards.entry(entry.key.prefix(SHARD_BITS)).or_default();
        if entry.countable || !request.tags.is_empty() {
            entry.text = u32::try_from(shard.text.len())?;
            let [_, oligo, .., error, cigar, tag, position] = columns;
            for (field, end) in [(oligo, b'\t'), (error, b'\t'), (cigar, b'\t'), (tag, b'\t'), (position, b'\n')] {
                shard.text.extend_from_slice(field);
                shard.text.push(end);
            }
            parsed.cs |= tag.contains(&b':'); // in every cs string but in no MD string
        }
        shard.entries.push(entry);
    }
    Ok(parsed)
}

/// Columns of a dictionary row: barcode, oligos, reads per oligo, reads, flag, flag per oligo, error,
/// CIGAR, MD or cs, start:stop. Rows of flags 0 and 2 have one oligo, or `*` if none aligned.
fn parse_row<K: BarcodeKey>(line: &[u8], max_error: f64) -> Result<(Entry<K>, [&[u8]; 10])> {
    let line = line.strip_suffix(b"\r").unwrap_or(line);
    let mut columns = [&line[..0]; 10];
    let (mut found, mut start) = (0, 0);
    for end in memchr_iter(b'\t', line).chain([line.len()]) {
        if let Some(column) = columns.get_mut(found) {
            *column = &line[start..end];
        }
        found += 1;
        start = end + 1;
    }
    ensure!(found == columns.len(), "expected {} tab-separated columns, found {found}", columns.len());
    let [barcode, oligo, _, _, flag, _, error, ..] = columns;
    ensure!(!barcode.is_empty(), "the barcode is empty");
    let key = parse_barcode(barcode)?;
    let &[digit @ b'0'..=b'9'] = flag else {
        bail!("the flag (column 5) is '{}', not a single digit", String::from_utf8_lossy(flag));
    };
    let flag = digit - b'0';
    let mut countable = false;
    if matches!(flag, 0 | 2) && oligo != b"*" {
        let rate =
            std::str::from_utf8(error).ok().and_then(|e| e.parse::<f64>().ok()).filter(|r| r.is_finite() && *r >= 0.0);
        let rate = rate.with_context(|| {
            format!(
                "the error rate (column 7) is '{}', not a valid non-negative number",
                String::from_utf8_lossy(error)
            )
        })?;
        countable = rate <= max_error;
    }
    Ok((Entry { key, text: 0, flag, countable }, columns))
}

fn load_dictionary<K: BarcodeKey>(request: &CompileRequest) -> Result<Dictionary<K>> {
    let at_once = 2 * rayon::current_num_threads();
    let blocks = read_blocks(&request.dictionary, at_once)?;
    let mut dictionary =
        Dictionary { shards: (0..SHARDS).map(|_| DictionaryShard::default()).collect(), rows: 0, cs: false };
    loop {
        let window: Vec<Result<Block>> = blocks.iter().take(at_once).collect();
        if window.is_empty() {
            return Ok(dictionary);
        }
        let parsed: Vec<Result<ParsedBlock<K>>> =
            window.into_par_iter().map(|block| parse_block(&block?, request)).collect();
        for block in parsed {
            let block = block?;
            for (shard, part) in block.shards {
                dictionary.shards[shard].append(part)?;
            }
            dictionary.rows += block.rows;
            dictionary.cs |= block.cs;
        }
    }
}

/// Sums over the barcodes of each oligo, added to by all shards at once.
struct OligoTotals<'a> {
    cells: &'a [Cell],
    /// per oligo: reads in each replicate, barcodes in each replicate, barcodes in any replicate of each cell
    totals: Vec<Mutex<HashMap<Vec<u8>, Vec<u64>>>>,
    hasher: ahash::RandomState,
    replicates: usize,
}

impl<'a> OligoTotals<'a> {
    fn new(request: &'a CompileRequest) -> Self {
        Self {
            cells: &request.cells,
            totals: (0..1024).map(|_| Mutex::default()).collect(),
            hasher: ahash::RandomState::with_seeds(1, 2, 3, 4),
            replicates: request.replicates.len(),
        }
    }

    fn add(&self, oligo: &[u8], counts: &[u64]) {
        let part = self.id(oligo) as usize % self.totals.len();
        let mut part = self.totals[part].lock().unwrap();
        let width = 2 * self.replicates + self.cells.len();
        let totals = part.entry_ref(oligo).or_insert_with(|| vec![0; width]);
        let (reads, barcodes) = totals.split_at_mut(self.replicates);
        let (barcodes, any) = barcodes.split_at_mut(self.replicates);
        for (r, &count) in counts.iter().enumerate() {
            reads[r] += count;
            barcodes[r] += u64::from(count > 0);
        }
        for (cell, any) in self.cells.iter().zip(any) {
            *any += u64::from(cell.replicates.iter().any(|&r| counts[r] > 0));
        }
    }

    /// A number that stands for the oligo.
    fn id(&self, oligo: &[u8]) -> u64 {
        self.hasher.hash_one(oligo)
    }

    /// Do the barcodes that were `seen` sit on the right oligos? For each cell type with RNA.
    fn contradicted(&self, plasmid: usize, seen: Seen) -> BTreeMap<String, Contradicted> {
        let reads = |totals: &[u64], cell: usize| self.cells[cell].replicates.iter().map(|&r| totals[r]).sum::<u64>();
        let mut found = BTreeMap::new();
        let mut barcodes = Barcodes { oligo: seen.oligo, plasmid: seen.plasmid, rna: vec![] };
        for (cell, rna) in seen.rna.into_iter().enumerate().filter(|(cell, _)| *cell != plasmid) {
            barcodes.rna = rna;
            let activity: HashMap<u64, f64> = self
                .totals
                .iter()
                .flat_map(|part| {
                    let part = part.lock().unwrap();
                    let row = |(oligo, totals): (&Vec<u8>, &Vec<u64>)| {
                        let dna = reads(totals, plasmid);
                        (dna > 0).then(|| (self.id(oligo), reads(totals, cell) as f64 / dna as f64))
                    };
                    part.iter().filter_map(row).collect::<Vec<_>>()
                })
                .collect();
            found.insert(self.cells[cell].name.clone(), contradicted(&barcodes, |oligo| activity.get(&oligo).copied()));
        }
        found
    }

    /// Write both oligo tables, sorted by oligo; returns the number of oligos.
    fn write(self, request: &CompileRequest) -> Result<u64> {
        let mut rows: Vec<_> = self.totals.into_iter().flat_map(|part| part.into_inner().unwrap()).collect();
        rows.par_sort_unstable_by(|a, b| a.0.cmp(&b.0));
        let replicates: Vec<&str> = request.replicates.iter().map(|r| r.name.as_str()).collect();
        let any: Vec<String> = request.cells.iter().map(|c| format!("any:{}", c.name)).collect();
        let barcode_columns: Vec<&str> = replicates.iter().copied().chain(any.iter().map(String::as_str)).collect();
        for (path, names, columns) in [
            (&request.oligo_counts, &replicates, 0..self.replicates),
            (&request.oligo_barcodes, &barcode_columns, self.replicates..self.replicates + barcode_columns.len()),
        ] {
            let mut out = TextOut::create(path)?;
            out.write_chunks(vec![format!("Oligo\t{}\n", names.join("\t")).into_bytes()])?;
            let text = rows.par_chunks(1 << 14).map(|rows| {
                let mut text = vec![];
                for (oligo, totals) in rows {
                    text.extend_from_slice(oligo);
                    push_columns(&mut text, totals[columns.clone()].iter().copied());
                }
                text
            });
            out.write_chunks(text.collect())?;
            out.finish()?;
        }
        Ok(rows.len() as u64)
    }
}

/// Appends `<TAB>value` for each value and ends the line.
fn push_columns(text: &mut Vec<u8>, values: impl Iterator<Item = u64>) {
    for value in values {
        text.push(b'\t');
        push_number(text, value);
    }
    text.push(b'\n');
}

/// What one shard, or all of them, contributes to the summary.
#[derive(Default)]
struct Totals {
    duplicate_rows: u64,
    countable: u64,
    good_above_max_error: u64,
    counted: u64,
    /// per replicate: barcodes missing from the dictionary, then by dictionary flag
    flags: Vec<[Tally; 11]>,
    counted_by: Vec<Tally>,
}

impl Totals {
    fn new(replicates: usize) -> Self {
        let flags = vec![Default::default(); replicates];
        let counted_by = vec![Tally::default(); replicates];
        Self { flags, counted_by, ..Default::default() }
    }

    fn merge(&mut self, other: &Self) {
        self.duplicate_rows += other.duplicate_rows;
        self.countable += other.countable;
        self.good_above_max_error += other.good_above_max_error;
        self.counted += other.counted;
        let pairs = self.flags.as_flattened_mut().iter_mut().zip(other.flags.as_flattened());
        for (total, part) in pairs.chain(self.counted_by.iter_mut().zip(&other.counted_by)) {
            total.add(part.barcodes, part.reads);
        }
    }
}

/// Barcodes with enough reads of the plasmid to judge their RNA.
#[derive(Default)]
struct Seen {
    oligo: Vec<u64>,
    plasmid: Vec<u32>,
    /// for each cell type
    rna: Vec<Vec<u32>>,
}

impl Seen {
    fn new(cells: usize) -> Self {
        Self { rna: vec![vec![]; cells], ..Default::default() }
    }

    fn add(&mut self, oligo: u64, plasmid: usize, cells: &[Cell], counts: &[u64]) {
        let reads = |cell: &Cell| cell.replicates.iter().map(|&r| counts[r]).sum::<u64>();
        let number = |n: u64| u32::try_from(n).unwrap_or(u32::MAX);
        let dna = reads(&cells[plasmid]);
        if dna >= PLASMID_READS {
            self.oligo.push(oligo);
            self.plasmid.push(number(dna));
            self.rna.iter_mut().zip(cells).for_each(|(rna, cell)| rna.push(number(reads(cell))));
        }
    }

    fn append(&mut self, mut other: Self) {
        self.oligo.append(&mut other.oligo);
        self.plasmid.append(&mut other.plasmid);
        self.rna.iter_mut().zip(&mut other.rna).for_each(|(all, part)| all.append(part));
    }
}

/// The text one shard contributes to each output.
struct Joined {
    totals: Totals,
    seen: Seen,
    count_table: Vec<u8>,
    cell_tables: Vec<Vec<u8>>,
    tags: Vec<Vec<u8>>,
}

/// Merge the sorted dictionary shard with the sorted barcode counts of every replicate.
fn join<K: BarcodeKey>(
    mut shard: DictionaryShard<K>, replicates: &[&[(K, u64)]], request: &CompileRequest, oligos: &OligoTotals,
) -> Joined {
    let mut out = Joined {
        totals: Totals::new(replicates.len()),
        seen: Seen::new(request.cells.len()),
        count_table: vec![],
        cell_tables: vec![vec![]; request.cell_tables.len()],
        tags: vec![vec![]; request.tags.len()],
    };
    out.totals.duplicate_rows = shard.sort();
    let mut next = vec![0; replicates.len()];
    let mut counts = vec![0; replicates.len()];
    let mut barcode = vec![];
    for entry in &shard.entries {
        counts.fill(0);
        for (r, rows) in replicates.iter().enumerate() {
            while let Some(&(key, count)) = rows.get(next[r]).filter(|row| row.0 <= entry.key) {
                next[r] += 1;
                let known = key == entry.key;
                out.record(r, key, count, known.then_some(entry), &shard);
                if known {
                    counts[r] = count;
                }
            }
        }
        out.totals.countable += u64::from(entry.countable);
        out.totals.good_above_max_error += u64::from(entry.flag == 0 && !entry.countable);
        if !entry.countable || counts.iter().all(|&count| count == 0) {
            continue;
        }
        out.totals.counted += 1;
        for (tally, &count) in out.totals.counted_by.iter_mut().zip(&counts) {
            tally.add(u64::from(count > 0), count);
        }
        barcode.clear();
        entry.key.unpack_into(&mut barcode);
        barcode.push(b'\t');
        let alignment = shard.text(entry);
        let oligo = &alignment[..memchr(b'\t', alignment).expect("five columns")];
        oligos.add(oligo, &counts);
        if let Some(plasmid) = request.plasmid {
            out.seen.add(oligos.id(oligo), plasmid, &request.cells, &counts);
        }
        out.count_table.extend_from_slice(&barcode);
        out.count_table.extend_from_slice(alignment);
        push_columns(&mut out.count_table, counts.iter().copied());
        for (table, text) in request.cell_tables.iter().zip(&mut out.cell_tables) {
            if request.keep_empty_rows || table.columns.iter().any(|&r| counts[r] > 0) {
                text.extend_from_slice(&barcode);
                text.extend_from_slice(oligo);
                push_columns(text, table.columns.iter().map(|&r| counts[r]));
            }
        }
    }
    for (r, rows) in replicates.iter().enumerate() {
        for &(key, count) in &rows[next[r]..] {
            out.record(r, key, count, None, &shard);
        }
    }
    out
}

impl Joined {
    /// Account for a barcode of a replicate and its dictionary row, if it has one.
    fn record<K: BarcodeKey>(
        &mut self, replicate: usize, key: K, count: u64, row: Option<&Entry<K>>, shard: &DictionaryShard<K>,
    ) {
        self.totals.flags[replicate][row.map_or(0, |row| 1 + row.flag as usize)].add(1, count);
        let Some(tags) = self.tags.get_mut(replicate) else {
            return;
        };
        // barcode, count, status, oligo, flag, barcode, error, CIGAR, MD or cs, start:stop
        let barcode = key.to_text();
        let Some(row) = row else {
            tags.extend(format!("{barcode}\t{count}\t-9\t-\t-\t{barcode}\tNA\tNA\tNA\tNA\n").bytes());
            return;
        };
        let (flag, text) = (row.flag, shard.text(row));
        let status = ["0", "-4", "-5", "-6"][flag.min(3) as usize];
        let (oligo, alignment) = text.split_at(memchr(b'\t', text).expect("five columns"));
        tags.extend(format!("{barcode}\t{count}\t{status}\t").bytes());
        tags.extend_from_slice(oligo);
        tags.extend(format!("\t{flag}\t{barcode}").bytes());
        tags.extend_from_slice(alignment);
        tags.push(b'\n');
    }
}

struct Outputs {
    count_table: TextOut,
    cell_tables: Vec<TextOut>,
    tags: Vec<TextOut>,
}

impl Outputs {
    fn create(request: &CompileRequest, cs: bool) -> Result<Self> {
        let table = |path: &Path, first: &str, columns: &[usize]| -> Result<TextOut> {
            let mut header = first.to_string();
            for &r in columns {
                header += "\t";
                header += &request.replicates[r].name;
            }
            let mut out = TextOut::create(path)?;
            out.write_chunks(vec![(header + "\n").into_bytes()])?;
            Ok(out)
        };
        let alignment = if cs { "cs" } else { "MD" };
        let first = format!("Barcode\tOligo\tError\tCIGAR\t{alignment}\tAln_Start:Stop");
        let all: Vec<usize> = (0..request.replicates.len()).collect();
        let cell_tables = request.cell_tables.iter().map(|t| table(&t.path, "Barcode\tOligo", &t.columns));
        Ok(Self {
            count_table: table(&request.count_table, &first, &all)?,
            cell_tables: cell_tables.collect::<Result<_>>()?,
            tags: request.tags.iter().map(TextOut::create).collect::<Result<_>>()?,
        })
    }

    fn write(&mut self, mut shards: Vec<Joined>) -> Result<()> {
        let mut take = |text: &dyn Fn(&mut Joined) -> &mut Vec<u8>| -> Vec<Vec<u8>> {
            shards.iter_mut().map(|shard| std::mem::take(text(shard))).collect()
        };
        self.count_table.write_chunks(take(&|shard| &mut shard.count_table))?;
        for (i, out) in self.cell_tables.iter_mut().enumerate() {
            out.write_chunks(take(&|shard| &mut shard.cell_tables[i]))?;
        }
        for (i, out) in self.tags.iter_mut().enumerate() {
            out.write_chunks(take(&|shard| &mut shard.tags[i]))?;
        }
        Ok(())
    }

    fn finish(self) -> Result<()> {
        self.count_table.finish()?;
        self.cell_tables.into_iter().chain(self.tags).try_for_each(TextOut::finish)
    }
}

fn compile_with<K: BarcodeKey>(request: &CompileRequest) -> Result<CompileSummary> {
    let mut tables: Vec<BarcodeTable<K>> =
        request.replicates.iter().map(|r| BarcodeTable::open(&r.barcodes)).collect::<Result<_>>()?;
    let mut dictionary = load_dictionary::<K>(request)?;
    let mut outputs = Outputs::create(request, dictionary.cs)?;
    let oligos = OligoTotals::new(request);
    let mut totals = Totals::new(request.replicates.len());
    let mut seen = Seen::new(request.cells.len());
    for (window, shards) in dictionary.shards.chunks_mut(WINDOW).enumerate() {
        let first = window * WINDOW;
        let rows: Vec<Result<Rows<K>>> = tables.par_iter_mut().map(|table| table.take_until(first + WINDOW)).collect();
        let rows: Vec<Rows<K>> = rows.into_iter().collect::<Result<_>>()?;
        let mut joined: Vec<Joined> = shards
            .par_iter_mut()
            .enumerate()
            .map(|(i, shard)| {
                let rows: Vec<&[(K, u64)]> = rows.iter().map(|rows| of_shard(rows, first + i)).collect();
                join(std::mem::take(shard), &rows, request, &oligos)
            })
            .collect();
        for shard in &mut joined {
            totals.merge(&shard.totals);
            seen.append(std::mem::take(&mut shard.seen));
        }
        outputs.write(joined)?;
    }
    outputs.finish()?;
    let contradicted = request.plasmid.map(|plasmid| oligos.contradicted(plasmid, seen)).unwrap_or_default();
    let oligos = oligos.write(request)?;
    let replicates = request.replicates.iter().enumerate().map(|(r, replicate)| ReplicateSummary {
        name: replicate.name.clone(),
        flags: totals.flags[r]
            .iter()
            .enumerate()
            .filter(|(_, tally)| tally.barcodes > 0)
            .map(|(i, &tally)| (if i == 0 { "-".into() } else { (i - 1).to_string() }, tally))
            .collect(),
        counted: totals.counted_by[r],
    });
    Ok(CompileSummary {
        dictionary_rows: dictionary.rows,
        duplicate_rows: totals.duplicate_rows,
        countable_barcodes: totals.countable,
        good_above_max_error: totals.good_above_max_error,
        counted_barcodes: totals.counted,
        oligos,
        replicates: replicates.collect(),
        contradicted,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request(orientation: u8, offset: usize, length: usize) -> BarcodeRequest {
        BarcodeRequest { fastqs: vec![], output: "".into(), orientation, offset, length, threads: 1 }
    }

    #[test]
    fn barcode_position_and_orientation() {
        for (orientation, offset, read, expected) in [
            (2, 0, "ACGNTT", "ACGN"),
            (2, 1, "ACGNTT", "CGNT"),
            (1, 0, "ACGNTT", "NCGT"),
            (1, 1, "ACGNTT", "ANCG"),
            // reads that end inside the barcode or before it
            (2, 1, "ACG", "CG"),
            (1, 1, "ACG", "CG"),
            (2, 9, "ACG", ""),
        ] {
            let mut reversed = vec![];
            let barcode = read_barcode(read.as_bytes(), &request(orientation, offset, 4), &mut reversed);
            assert_eq!(std::str::from_utf8(barcode).unwrap(), expected, "{orientation} {offset} {read}");
        }
    }

    #[test]
    fn blocks_are_whole_numbered_lines() {
        // every line starts with its number; the text is several blocks long and lacks the last line end
        let lines: Vec<String> = (1..200_000).map(|n| format!("{n}\t{}", "x".repeat(n % 97))).collect();
        let text = lines.join("\n");
        let (send, blocks) = bounded(100);
        send_blocks(text.as_bytes(), &send).unwrap();
        drop(send);
        let blocks: Vec<Block> = blocks.iter().map(Result::unwrap).collect();
        assert!(blocks.len() > 2);
        for block in &blocks {
            assert!(block.text.starts_with(format!("{}\t", block.first_line).as_bytes()));
            assert!(block.text.ends_with(b"\n"));
        }
        let joined: Vec<u8> = blocks.into_iter().flat_map(|block| block.text).collect();
        assert_eq!(joined, (text + "\n").as_bytes());
    }

    #[test]
    fn numbers_are_decimal() {
        for n in [0, 7, 10, 1234567890, u64::MAX] {
            let mut text = vec![];
            push_number(&mut text, n);
            assert_eq!(text, n.to_string().as_bytes());
        }
    }

    #[test]
    fn reads_to_tables() {
        let dir = std::env::temp_dir().join(format!("mpra_count_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = |name: &str| dir.join(name);
        let row = |barcode: &str, oligo: &str, flag: u8, error: &str| {
            format!("{barcode}\t{oligo}\t1\t1\t{flag}\t{flag}\t{error}\t200=\t:200\t1:200\n")
        };
        let dictionary = [
            row("TTTT", "o1", 0, "0.050"),
            row("AAAA", "o1", 0, "0.000"),
            row("CCCC", "o1,o2", 1, "0.000,0.000"),
            row("GGGG", "o2", 2, "0.050"), // failed before its error rate was rounded; counted
            row("AAAA", "o2", 0, "0.010"), // replaces the row above
        ];
        std::fs::write(file("dictionary"), dictionary.concat()).unwrap();
        let mut replicates = vec![];
        for (name, reads) in [("P", vec!["AAAAC", "TTTT", "CCCC", "ACGT"]), ("K", vec!["AAAA", "AAAA", "GGGG", "GG"])] {
            let fastq: String = reads.iter().map(|r| format!("@r\n{r}\n+\n{}\n", "I".repeat(r.len()))).collect();
            std::fs::write(file("fastq"), fastq).unwrap();
            let request = BarcodeRequest { fastqs: vec![file("fastq")], output: file(name), ..request(2, 0, 4) };
            let summary = count_barcodes(&request).unwrap();
            assert_eq!((summary.reads, summary.short_reads), (4, u64::from(name == "K")));
            replicates.push(Replicate { name: name.into(), barcodes: file(name) });
        }
        let summary = compile_counts(&CompileRequest {
            dictionary: file("dictionary"),
            max_error: 0.05,
            replicates,
            cells: vec![],
            plasmid: None,
            count_table: file("count"),
            cell_tables: vec![CellTable { path: file("counts"), columns: vec![1] }],
            keep_empty_rows: false,
            oligo_counts: file("oligo_counts"),
            oligo_barcodes: file("oligo_barcodes"),
            tags: vec![],
            threads: 2,
        })
        .unwrap();
        let text = |name| std::fs::read_to_string(file(name)).unwrap();
        let expected = "Barcode\tOligo\tError\tCIGAR\tcs\tAln_Start:Stop\tP\tK\n\
                        AAAA\to2\t0.010\t200=\t:200\t1:200\t1\t2\n\
                        GGGG\to2\t0.050\t200=\t:200\t1:200\t0\t1\n\
                        TTTT\to1\t0.050\t200=\t:200\t1:200\t1\t0\n";
        assert_eq!(text("count"), expected);
        assert_eq!(text("counts"), "Barcode\tOligo\tK\nAAAA\to2\t2\nGGGG\to2\t1\n");
        assert_eq!(text("oligo_counts"), "Oligo\tP\tK\no1\t1\t0\no2\t1\t3\n");
        assert_eq!(text("oligo_barcodes"), "Oligo\tP\tK\no1\t1\t0\no2\t1\t2\n");
        assert_eq!((summary.dictionary_rows, summary.duplicate_rows, summary.counted_barcodes), (5, 1, 3));
        let flags: Vec<_> =
            summary.replicates[0].flags.iter().map(|(f, t)| (f.as_str(), t.barcodes, t.reads)).collect();
        assert_eq!(flags, [("-", 1, 1), ("0", 2, 2), ("1", 1, 1)]);
        assert_eq!(summary.replicates[1].counted, Tally { barcodes: 2, reads: 3 });
        std::fs::remove_dir_all(dir).unwrap();
    }
}
