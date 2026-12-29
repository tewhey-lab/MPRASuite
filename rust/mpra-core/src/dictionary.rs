//! Collecting (barcode, oligo) evidence and writing the barcode-oligo dictionary.
//!
//! One line per barcode, ten tab-separated columns as in the legacy `.ct.parsed` file:
//! barcode, oligo(s), reads per oligo, reads, flag, flag per oligo, error, CIGAR, tag, start:length.
//! Flag 0: one oligo, aligned within the error limit; 1: several oligos, unresolved; 2: no good alignment.

use crate::align::{Alignment, Placement, Reference, Thousandths, Worker, AMBIGUOUS, UNMAPPED};
use crate::barcode::BarcodeKey;
use crate::collate::cmp_en_us;
use crate::fastq;
use crate::output::TextOut;
use ahash::RandomState;
use anyhow::{bail, Context, Result};
use hashbrown::HashMap;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use std::path::Path;
use std::sync::{Arc, Mutex};

const SHARD_BITS: u32 = 12;

pub struct Evidence<K> {
    pub barcode: K,
    pub oligo: u32,
    pub alignment: Option<Arc<Alignment>>,
}

struct Entry {
    reads: u32,
    best: Option<Arc<Alignment>>,
}

/// Alignment error in thousandths; unmapped reads count as 1.
fn error_of(oligo: u32, a: &Option<Arc<Alignment>>) -> u16 {
    match a {
        _ if oligo == UNMAPPED => 1000,
        Some(a) => a.error,
        None => 0,
    }
}

/// How barcodes seen with several oligos are resolved: the one with the most reads wins, unless another one has too many. The limits are
/// shares of the reads of the main oligo, and equal reads are always too many.
pub struct Resolver {
    pub limit: f64,
    /// For oligos that are similar to the main one, because a misread base makes one look like the other. If both match perfectly, they are
    /// taken for two molecules, with the same limit as all others.
    pub similar_limit: f64,
    pub similar: Similar,
    /// Two sequences are similar if at most so many thousandths of their bases differ.
    pub within: u16,
}

/// Which oligos are similar to each other?
pub enum Similar {
    BySequence,
    /// The rule of `parse_map.pl` for saturation mutagenesis: those with the same parent. `parents[oligo]` lists the parent of each id that the
    /// oligo stands for. If there are several, all of them must agree.
    ByParent(Vec<Vec<u32>>),
}

/// Ways to say, in capitals, that an oligo has no parent.
const NO_PARENT: [&str; 7] = ["", "NA", "N/A", "NAN", "NONE", "NULL", "."];

impl Similar {
    /// `attributes` needs the columns `ID` and `sat_ref_parent`. Oligos without a parent (`NA`) are
    /// each their own family unless `na_is_one_family`, which is what releases before 2024 did.
    /// `reproduce_errors` also treats all empty parents, and all oligos missing from the table, as one family.
    pub fn by_parent(
        reference: &Reference, attributes: &Path, na_is_one_family: bool, reproduce_errors: bool,
    ) -> Result<Self> {
        let mut lines = fastq::open_text(attributes)?.lines();
        let at = || format!("saturation-mutagenesis attributes {}", attributes.display());
        let header = lines.next().with_context(|| format!("{} is empty", at()))??;
        let cells = |line: &str| -> Vec<String> {
            line.trim_end_matches(['\r', '\n']).split('\t').map(|c| c.trim_matches('"').to_string()).collect()
        };
        let names = cells(&header);
        let column =
            |name: &str| names.iter().position(|c| c == name).with_context(|| format!("{}: no column {name}", at()));
        let (id_col, parent_col) = (column("ID")?, column("sat_ref_parent")?);
        let mut families: HashMap<String, u32> = HashMap::new();
        let mut parent_of: HashMap<String, (u32, String)> = HashMap::new();
        let mut next = 1; // 0: ids that the attributes do not mention
        for (n, line) in lines.enumerate() {
            let line = line.with_context(|| format!("cannot read {}", at()))?;
            if line.trim_end().is_empty() {
                continue;
            }
            let cells = cells(&line);
            let (Some(id), Some(parent)) = (cells.get(id_col), cells.get(parent_col)) else {
                bail!("{}, line {}: too few columns", at(), n + 2);
            };
            let none =
                parent == "NA" || (!reproduce_errors && NO_PARENT.contains(&&parent.trim().to_ascii_uppercase()[..]));
            if let (false, Some((_, other))) = (reproduce_errors, parent_of.get(id).filter(|p| p.1 != *parent)) {
                bail!("{}, line {}: {id} has the parent {parent:?}, but {other:?} in an earlier line", at(), n + 2);
            }
            let family = if none && !na_is_one_family {
                next += 1;
                next - 1
            } else {
                *families.entry(parent.to_string()).or_insert_with(|| {
                    next += 1;
                    next - 1
                })
            };
            parent_of.insert(id.clone(), (family, parent.clone()));
        }
        let ids = |name: &str| {
            let name = name.strip_prefix('(').unwrap_or(name);
            let name = name.strip_suffix(')').unwrap_or(name);
            name.split(';').map(|id| parent_of.get(id).map_or(0, |p| p.0)).collect::<Vec<_>>()
        };
        let parents: Vec<Vec<u32>> = reference.oligos.iter().map(|o| ids(&o.name)).collect();
        if parents.iter().flatten().all(|&p| p == 0) {
            bail!("{} shares no ID with the reference", at());
        }
        let missing = parents.iter().filter(|p| p.contains(&0)).count();
        if let (false, Some(i)) = (reproduce_errors, parents.iter().position(|p| p.contains(&0))) {
            bail!("{}: {missing} oligos of the reference are missing, for example {}", at(), reference.oligos[i].name);
        }
        Ok(Self::ByParent(parents))
    }
}

impl Resolver {
    /// Index of the oligo the barcode belongs to, or `None` if the conflict stands.
    fn winner(&self, rows: &[Row], reference: &Reference) -> Option<usize> {
        let top = (0..rows.len()).max_by_key(|&i| (rows[i].reads, std::cmp::Reverse(i)))?;
        let main = &rows[top];
        let conflict = |other: &Row| {
            other.reads == main.reads
                || f64::from(other.reads) / f64::from(main.reads) > self.limit(main, other, reference)
        };
        (!rows.iter().enumerate().any(|(i, r)| i != top && conflict(r))).then_some(top)
    }

    /// The largest share of the reads of `main` that `other` may have.
    fn limit(&self, main: &Row, other: &Row, reference: &Reference) -> f64 {
        if !(is_perfect(main) && is_perfect(other)) && self.are_similar(main.oligo, other.oligo, reference) {
            self.similar_limit
        } else {
            self.limit
        }
    }

    fn are_similar(&self, a: u32, b: u32, reference: &Reference) -> bool {
        match &self.similar {
            Similar::BySequence => reference.are_similar(a, b, self.within),
            Similar::ByParent(parents) => match (parents.get(a as usize), parents.get(b as usize)) {
                (Some(a), Some(b)) => a.iter().all(|x| b.iter().all(|y| x == y)),
                _ => false,
            },
        }
    }
}

struct Row {
    oligo: u32,
    reads: u32,
    best: Option<Arc<Alignment>>,
}

/// Does at least one read of the barcode agree with all bases of the oligo?
fn is_perfect(row: &Row) -> bool {
    error_of(row.oligo, &row.best) == 0
}

type Shard<K> = HashMap<(K, u32), Entry, RandomState>;

/// All reads of the alphabetically last barcode, for [`Settings::reproduce_errors`].
struct Tail<K> {
    barcode: Option<K>,
    reads: Vec<Placement>,
}

pub struct Settings {
    pub max_error: u16,
    pub resolver: Resolver,
    /// Two defects of the old scripts: `Ct_seq.pl` gave the very last line of its input the alignment of
    /// the line before it, and the barcodes per oligo left out those whose conflict had been resolved.
    pub reproduce_errors: bool,
}

pub struct Dictionary<K> {
    shards: Vec<Mutex<Shard<K>>>,
    tail: Mutex<Tail<K>>,
    settings: Settings,
}

#[derive(Default, serde::Serialize, Clone, Debug)]
pub struct Totals {
    pub barcodes: u64,
    /// before / after resolving barcodes with several oligos
    pub barcodes_with_conflict: u64,
    pub conflicts_resolved: u64,
    pub barcodes_assigned: u64,
    pub barcodes_conflicting: u64,
    pub barcodes_unassigned: u64,
    /// reads of the barcodes in each of these groups
    pub reads_assigned: u64,
    pub reads_conflicting: u64,
    pub reads_unassigned: u64,
    pub oligos_covered: u64,
    /// assigned barcodes by the error of their best read, in thousandths
    pub assigned_by_error: BTreeMap<u16, u64>,
    pub second_oligo: SecondOligo,
    pub agreement: Agreement,
}

/// Do the reads of a barcode name the same oligo? Only of barcodes whose main oligo matches well, with two reads or more.
#[derive(Default, serde::Serialize, Clone, Debug)]
pub struct Agreement {
    pub barcodes: u64,
    /// those of which all reads name the main oligo
    pub agreeing_barcodes: u64,
    /// Take any read, and another one of its barcode: how often do both name the main oligo?
    pub any_two_reads: Option<f64>,
    /// The same without unclear reads, which have too many errors or fit several oligos of the locus equally well. The old aligner gives
    /// them an oligo, too, so that it has no such number.
    pub any_two_clear_reads: Option<f64>,
    #[serde(skip)]
    all: Pairs,
    #[serde(skip)]
    clear: Pairs,
}

/// In whole numbers, so that the order of the barcodes does not matter.
#[derive(Default, Clone, Debug)]
struct Pairs {
    reads: u64,
    /// sum of the share of the other reads that agree over all reads, in millionths
    agreeing: u64,
}

impl Pairs {
    fn add(&mut self, reads: u32, main: u32) {
        if reads > 1 {
            let (n, m) = (u128::from(reads), u128::from(main));
            self.reads += u64::from(reads);
            self.agreeing += (1_000_000 * m * m.saturating_sub(1) / (n - 1)) as u64;
        }
    }

    fn join(&mut self, o: &Self) {
        self.reads += o.reads;
        self.agreeing += o.agreeing;
    }

    fn share(&self) -> Option<f64> {
        (self.reads > 0).then(|| (self.agreeing as f64 / self.reads as f64).round() / 1e6)
    }
}

impl Agreement {
    /// One barcode: its reads, those that are not unclear if that is known, and those of the main oligo.
    fn add(&mut self, all: u32, clear: Option<u32>, main: u32) {
        self.barcodes += u64::from(all > 1);
        self.agreeing_barcodes += u64::from(all > 1 && all == main);
        self.all.add(all, main);
        if let Some(clear) = clear {
            self.clear.add(clear, main);
        }
    }

    fn join(&mut self, o: &Self) {
        self.barcodes += o.barcodes;
        self.agreeing_barcodes += o.agreeing_barcodes;
        self.all.join(&o.all);
        self.clear.join(&o.clear);
        (self.any_two_reads, self.any_two_clear_reads) = (self.all.share(), self.clear.share());
    }
}

/// So many reads show the sequence of a barcode's molecule rather than the errors of the reads.
const WELL_READ: u32 = 5;

/// The barcodes assigned to one oligo.
#[derive(Default, Clone)]
struct OligoTally {
    barcodes: u32,
    reads: u64,
    /// with two reads or more; many of those with a single one are misread copies of another barcode
    seen_twice: u32,
    /// with [`WELL_READ`] or more, and those of them that show exactly the sequence of the oligo
    well_read: u32,
    exact: u32,
}

/// Oligos of which fewer than this share of the well-read barcodes are exact are looked at more closely.
const FEW_EXACT: f64 = 0.2;

/// Barcodes with several oligos by the reads of the second one, in percent of those of the main oligo, rounded up to a multiple of
/// [`STEP`]. 101 stands for equal reads, which no limit accepts. The first group has the limit for similar oligos, the others the general
/// one. Reads that match no oligo well count as a different one. Only barcodes whose main oligo matches well.
#[derive(Default, serde::Serialize, Clone, Debug)]
pub struct SecondOligo {
    pub similar: BTreeMap<u16, u64>,
    pub similar_both_perfect: BTreeMap<u16, u64>,
    pub different: BTreeMap<u16, u64>,
}

const STEP: u64 = 5;

impl SecondOligo {
    /// One barcode.
    fn new(main: &Row, second: &Row, similar: bool) -> Self {
        let (all, part) = (u64::from(main.reads), u64::from(second.reads));
        let share = if part == all { 101 } else { (100 * part).div_ceil(STEP * all) * STEP };
        let mut s = Self::default();
        let group = match similar {
            true if is_perfect(main) && is_perfect(second) => &mut s.similar_both_perfect,
            true => &mut s.similar,
            false => &mut s.different,
        };
        group.insert(share as u16, 1);
        s
    }

    fn join(&mut self, other: Self) {
        let groups = [
            (&mut self.similar, other.similar),
            (&mut self.similar_both_perfect, other.similar_both_perfect),
            (&mut self.different, other.different),
        ];
        for (mine, its) in groups {
            its.into_iter().for_each(|(share, n)| *mine.entry(share).or_default() += n);
        }
    }
}

impl<K: BarcodeKey> Dictionary<K> {
    pub fn new(settings: Settings) -> Self {
        let hasher = RandomState::with_seeds(5, 6, 7, 8);
        Self {
            shards: (0..1usize << SHARD_BITS).map(|_| Mutex::new(HashMap::with_hasher(hasher.clone()))).collect(),
            tail: Mutex::new(Tail { barcode: None, reads: vec![] }),
            settings,
        }
    }

    /// Does `a` describe the barcode-oligo pair better than `b`? Order of arrival never matters.
    fn better(&self, a: &Option<Arc<Alignment>>, b: &Option<Arc<Alignment>>) -> bool {
        match (a, b) {
            (Some(a), Some(b)) if !Arc::ptr_eq(a, b) && a != b => {
                let pass = a.error <= self.settings.max_error;
                a.error.cmp(&b.error).then_with(|| a.legacy_order(b, pass)) == Ordering::Less
            }
            (None, Some(_)) => true,
            _ => false,
        }
    }

    pub fn add(&self, batch: &mut Vec<Evidence<K>>) {
        if self.settings.reproduce_errors {
            if let Some(last) = batch.iter().map(|e| e.barcode).max() {
                let mut tail = self.tail.lock().unwrap();
                if tail.barcode < Some(last) {
                    *tail = Tail { barcode: Some(last), reads: vec![] };
                }
                if tail.barcode == Some(last) {
                    let new = batch.iter().filter(|e| e.barcode == last).map(|e| (e.oligo, e.alignment.clone()));
                    tail.reads.extend(new);
                }
            }
        }
        batch.sort_unstable_by_key(|e| e.barcode.prefix(SHARD_BITS));
        let mut items = batch.drain(..).peekable();
        while let Some(first) = items.peek() {
            let shard = first.barcode.prefix(SHARD_BITS);
            let mut map = self.shards[shard].lock().unwrap();
            while let Some(e) = items.next_if(|e| e.barcode.prefix(SHARD_BITS) == shard) {
                match map.entry((e.barcode, e.oligo)) {
                    hashbrown::hash_map::Entry::Occupied(mut o) => {
                        let entry = o.get_mut();
                        entry.reads += 1;
                        if self.better(&e.alignment, &entry.best) {
                            entry.best = e.alignment;
                        }
                    }
                    hashbrown::hash_map::Entry::Vacant(v) => {
                        v.insert(Entry { reads: 1, best: e.alignment });
                    }
                }
            }
        }
    }

    /// Write the dictionary and its two histograms; consumes the evidence shard by shard.
    /// `oligos` is a table with the barcodes of every oligo of the reference.
    pub fn write(
        self, reference: &Reference, dictionary: &Path, plothist: &Path, hist: &Path, oligos: &Path,
    ) -> Result<Totals> {
        let last = self.last_group(reference);
        let mut out = TextOut::create(dictionary)?;
        let mut totals = Totals::default();
        let mut per_oligo = vec![OligoTally::default(); reference.oligos.len()];
        let mut inexact = vec![];
        let mut depth: BTreeMap<u32, u64> = BTreeMap::new();
        let settings = &self.settings;
        let mut shards: Vec<Shard<K>> = self.shards.into_iter().map(|m| m.into_inner().unwrap()).collect();
        // a bounded number of formatted shards in memory at a time
        for group in shards.chunks_mut(rayon::current_num_threads() * 4) {
            let done: Vec<ShardText> = group
                .par_iter_mut()
                .map(|s| format_shard(std::mem::take(s), settings, reference, last.as_ref()))
                .collect();
            let mut texts = Vec::with_capacity(done.len());
            for s in done {
                totals.barcodes += s.totals.barcodes;
                totals.barcodes_with_conflict += s.totals.barcodes_with_conflict;
                totals.conflicts_resolved += s.totals.conflicts_resolved;
                totals.barcodes_assigned += s.totals.barcodes_assigned;
                totals.barcodes_conflicting += s.totals.barcodes_conflicting;
                totals.barcodes_unassigned += s.totals.barcodes_unassigned;
                totals.reads_assigned += s.totals.reads_assigned;
                totals.reads_conflicting += s.totals.reads_conflicting;
                totals.reads_unassigned += s.totals.reads_unassigned;
                for (e, n) in s.totals.assigned_by_error {
                    *totals.assigned_by_error.entry(e).or_default() += n;
                }
                totals.second_oligo.join(s.totals.second_oligo);
                totals.agreement.join(&s.totals.agreement);
                for (o, reads, exact) in s.assigned {
                    let tally = &mut per_oligo[o as usize];
                    tally.barcodes += 1;
                    tally.reads += u64::from(reads);
                    tally.seen_twice += u32::from(reads > 1);
                    tally.well_read += u32::from(reads >= WELL_READ);
                    tally.exact += u32::from(reads >= WELL_READ && exact);
                }
                inexact.extend(s.inexact);
                for (d, n) in s.depth {
                    *depth.entry(d).or_default() += n;
                }
                texts.push(s.text);
            }
            out.write_chunks(texts)?;
        }
        out.finish()?;

        let mut text = vec![];
        for (o, OligoTally { barcodes, reads, .. }) in reference.oligos.iter().zip(&per_oligo) {
            if *barcodes > 0 {
                totals.oligos_covered += 1;
                writeln!(text, "{}\t{barcodes}\t{reads}", o.name)?;
            }
        }
        write_text(plothist, text)?;
        write_text(oligos, oligo_table(reference, &per_oligo, inexact)?)?;
        let mut text = vec![];
        for (d, n) in depth {
            writeln!(text, "{d}\t{n}")?;
        }
        write_text(hist, text)?;
        Ok(totals)
    }

    /// The last barcode as the legacy end-of-file bug leaves it.
    fn last_group(&self, reference: &Reference) -> Option<LastGroup<K>> {
        let mut tail = self.tail.lock().unwrap();
        let barcode = tail.barcode?;
        let mut reads = std::mem::take(&mut tail.reads);
        if reads.len() < 2 {
            return None;
        }
        // full lines of the legacy alignment table after the barcode, in the order of its sort
        let mut worker = Worker::default();
        let mut line = |(oligo, a): &Placement| -> Vec<u8> {
            if *oligo >= AMBIGUOUS {
                return b"0\t*\t*\t0\t0\t*\t-\t\tFAIL\tNA\t*\tNA".to_vec();
            }
            let name = &reference.oligos[*oligo as usize].name;
            let mut v = format!("0\t{name}\t{name}\t").into_bytes();
            match a {
                Some(a) => v.extend(a.sort_text(a.error <= self.settings.max_error)),
                None => v.extend(reference.perfect_sort_text(&mut worker, *oligo)),
            }
            v
        };
        let mut lines: Vec<(Vec<u8>, Placement)> = reads.drain(..).map(|p| (line(&p), p)).collect();
        lines.sort_by(|a, b| cmp_en_us(&a.0, &b.0));
        let n = lines.len();
        let mut rows: Vec<Row> = vec![];
        // the overall flag, though, is right
        let good = |oligo, a| oligo != UNMAPPED && error_of(oligo, a) <= self.settings.max_error;
        let any_good = lines.iter().any(|(_, (oligo, a))| good(*oligo, a));
        for i in 0..n {
            let oligo = lines[i].1 .0;
            // the bug: the last line is counted for its own oligo, with the previous line's alignment
            let (from, alignment) = if i == n - 1 { lines[i - 1].1.clone() } else { lines[i].1.clone() };
            let error = error_of(from, &alignment);
            let borrowed = from != oligo;
            let shown = if borrowed { Some(reference.detached(from, &alignment)) } else { alignment };
            match rows.iter_mut().find(|r| r.oligo == oligo) {
                Some(r) => {
                    r.reads += 1;
                    if error < error_of(r.oligo, &r.best) {
                        r.best = shown;
                    }
                }
                None => rows.push(Row { oligo, reads: 1, best: shown }),
            }
        }
        Some(LastGroup { barcode, rows, any_good })
    }
}

struct LastGroup<K> {
    barcode: K,
    rows: Vec<Row>,
    any_good: bool,
}

struct ShardText {
    text: Vec<u8>,
    totals: Totals,
    /// oligo and reads of assigned barcodes, and whether a read shows exactly the oligo
    assigned: Vec<(u32, u32, bool)>,
    /// oligo and best read of the well-read ones without such a read
    inexact: Vec<(u32, Arc<Alignment>)>,
    depth: HashMap<u32, u64>,
}

fn format_shard<K: BarcodeKey>(
    shard: Shard<K>, settings: &Settings, reference: &Reference, last: Option<&LastGroup<K>>,
) -> ShardText {
    let mut entries: Vec<((K, u32), Entry)> = shard.into_iter().collect();
    entries.sort_unstable_by_key(|(k, _)| *k);
    let mut s = ShardText {
        text: Vec::with_capacity(entries.len() * 80),
        totals: Totals::default(),
        assigned: vec![],
        inexact: vec![],
        depth: HashMap::new(),
    };
    let mut entries = entries.into_iter().peekable();
    while let Some(((barcode, oligo), e)) = entries.next() {
        let mut rows = vec![Row { oligo, reads: e.reads, best: e.best }];
        while let Some(((_, oligo), e)) = entries.next_if(|((b, _), _)| *b == barcode) {
            rows.push(Row { oligo, reads: e.reads, best: e.best });
        }
        let last = last.filter(|l| l.barcode == barcode);
        if let Some(l) = last {
            rows = l.rows.iter().map(|r| Row { oligo: r.oligo, reads: r.reads, best: r.best.clone() }).collect();
        }
        s.add(barcode, rows, last.map(|l| l.any_good), settings, reference);
    }
    s
}

impl ShardText {
    /// `any_good` overrules whether a barcode with a single oligo has a good read.
    fn add<K: BarcodeKey>(
        &mut self, barcode: K, mut rows: Vec<Row>, any_good: Option<bool>, settings: &Settings, reference: &Reference,
    ) {
        let total: u32 = rows.iter().map(|r| r.reads).sum();
        let pass = |r: &Row| r.oligo < AMBIGUOUS && error_of(r.oligo, &r.best) <= settings.max_error;
        if rows.len() > 1 {
            pool_uncertain(&mut rows, reference, settings.max_error);
        }
        rows.sort_by(|a, b| {
            b.reads
                .cmp(&a.reads)
                .then_with(|| error_of(a.oligo, &a.best).cmp(&error_of(b.oligo, &b.best)))
                .then_with(|| a.oligo.cmp(&b.oligo))
        });
        *self.depth.entry(total).or_default() += 1;
        self.totals.barcodes += 1;
        // the legacy scripts counted unclear reads like any others
        let clear = reference.group(0).map(|_| rows.iter().filter(|r| pass(r)).map(|r| r.reads).sum());
        let main = rows[0].reads;

        let conflict = rows.len() > 1;
        // these numbers do not depend on the limits for a second oligo
        if pass(&rows[0]) {
            self.totals.agreement.add(total, clear, main);
            if conflict {
                let similar = settings.resolver.are_similar(rows[0].oligo, rows[1].oligo, reference);
                self.totals.second_oligo.join(SecondOligo::new(&rows[0], &rows[1], similar));
            }
        }
        if conflict {
            self.totals.barcodes_with_conflict += 1;
            if let Some(w) = settings.resolver.winner(&rows, reference) {
                rows = vec![rows.swap_remove(w)];
                self.totals.conflicts_resolved += 1;
            }
        }
        let t = &mut self.totals;
        let flag = if rows.len() > 1 {
            t.barcodes_conflicting += 1;
            t.reads_conflicting += u64::from(total);
            1
        } else if any_good.filter(|_| !conflict).unwrap_or(pass(&rows[0])) {
            t.barcodes_assigned += 1;
            t.reads_assigned += u64::from(total);
            *t.assigned_by_error.entry(error_of(rows[0].oligo, &rows[0].best)).or_default() += 1;
            // unmapped reads can pass if every error is allowed
            if !(conflict && settings.reproduce_errors) && rows[0].oligo < AMBIGUOUS {
                self.assigned.push((rows[0].oligo, total, is_perfect(&rows[0])));
                if let Some(best) = rows[0].best.as_ref().filter(|a| total >= WELL_READ && a.error > 0) {
                    self.inexact.push((rows[0].oligo, best.clone()));
                }
            }
            0
        } else {
            t.barcodes_unassigned += 1;
            t.reads_unassigned += u64::from(total);
            2
        };

        let out = &mut self.text;
        let shown: Vec<_> = rows.iter().map(|r| reference.describe_text(r.oligo, &r.best)).collect();
        barcode.unpack_into(out);
        list(out, rows.iter().map(|r| reference.name(r.oligo)));
        list(out, rows.iter().map(|r| r.reads));
        let _ = write!(out, "\t{total}\t{flag}");
        list(out, rows.iter().map(|r| if pass(r) { 0 } else { 2 }));
        list(out, rows.iter().map(|r| Thousandths(error_of(r.oligo, &r.best))));
        list(out, shown.iter().map(|s| &s.0));
        list(out, shown.iter().map(|s| &s.1));
        list(out, shown.iter().map(|s| &s.2));
        out.push(b'\n');
    }
}

/// So many unclear reads outweigh one clear read of the same locus, even if that has fewer errors: then the
/// molecule itself is unclear and the clear read owes its clarity to a sequencing error.
const OUTWEIGH: u32 = 4;

/// Reads that fit no oligo well, or several equally well, only tell which locus they are from. They agree
/// with a good match at that locus and are left out then, unless ambiguous reads outweigh it. Otherwise
/// those of one locus count as one row. If there is no good match at all, only the best row remains: there
/// is no conflict to report.
fn pool_uncertain(rows: &mut Vec<Row>, reference: &Reference, max_error: u16) {
    let mut loci: Vec<(u32, Vec<Row>)> = vec![];
    if reference.group(0).is_none() {
        return; // the legacy scripts counted unclear reads like any others
    }
    for r in std::mem::take(rows) {
        let group = reference.group(r.oligo).unwrap_or(UNMAPPED);
        match loci.iter_mut().find(|l| l.0 == group) {
            Some(l) => l.1.push(r),
            None => loci.push((group, vec![r])),
        }
    }
    let error = |r: &Row| error_of(r.oligo, &r.best);
    let good = |r: &Row| r.oligo < AMBIGUOUS && error(r) <= max_error;
    let mut unclear = vec![];
    for (_, found) in loci {
        let reads = found.iter().map(|r| r.reads).sum();
        let (clear, others): (Vec<Row>, Vec<Row>) = found.into_iter().partition(good);
        let clear_reads: u32 = clear.iter().map(|r| r.reads).sum();
        let least = clear.iter().map(error).min();
        let outweighed = others.iter().any(|r| {
            let weight = if least < Some(error(r)) { OUTWEIGH } else { 1 };
            r.oligo >= AMBIGUOUS
                && error(r) <= max_error
                && u64::from(r.reads) >= u64::from(weight) * u64::from(clear_reads)
        });
        if clear.is_empty() || outweighed {
            let best = others.into_iter().min_by_key(|r| (error(r), r.oligo));
            unclear.extend(best.map(|r| Row { reads, ..r }));
        } else {
            rows.extend(clear);
        }
    }
    if rows.is_empty() {
        rows.extend(unclear.into_iter().min_by_key(|r| (error(r), std::cmp::Reverse(r.reads), r.oligo)));
    } else {
        rows.extend(unclear);
    }
}

/// Oligo, barcodes, reads, barcodes with two reads or more, well-read barcodes and how many of them are exact. If these are few, also the
/// commonest other sequence among them, as difference from the oligo and aligned positions, and how many show it.
fn oligo_table(
    reference: &Reference, tallies: &[OligoTally], mut inexact: Vec<(u32, Arc<Alignment>)>,
) -> Result<Vec<u8>> {
    inexact.retain(|(o, _)| {
        let t = &tallies[*o as usize];
        f64::from(t.exact) < FEW_EXACT * f64::from(t.well_read)
    });
    let mut others: HashMap<u32, HashMap<(&str, String), u32>> = HashMap::new();
    // an MD string does not say which base was found or inserted, so that different sequences would look the same
    for (o, a) in inexact.iter().filter(|_| reference.shows_every_base()) {
        *others.entry(*o).or_default().entry((&a.tag, a.position())).or_default() += 1;
    }
    let mut text =
        b"oligo\tbarcodes\treads\tbarcodes_2_reads\tbarcodes_5_reads\texact\tother_sequence\tother_barcodes\n".to_vec();
    for (i, (o, t)) in reference.oligos.iter().zip(tallies).enumerate() {
        let OligoTally { barcodes, reads, seen_twice, well_read, exact } = t;
        write!(text, "{}\t{barcodes}\t{reads}\t{seen_twice}\t{well_read}\t{exact}", o.name)?;
        // the first in the alphabet if there are several
        let commonest =
            others.get(&(i as u32)).and_then(|s| s.iter().max_by_key(|(k, n)| (**n, std::cmp::Reverse(*k))));
        match commonest {
            Some(((tag, position), n)) => writeln!(text, "\t{tag} {position}\t{n}")?,
            None => writeln!(text, "\t\t0")?,
        }
    }
    Ok(text)
}

/// A tab, then the comma-separated items.
fn list<T: std::fmt::Display>(out: &mut Vec<u8>, items: impl Iterator<Item = T>) {
    for (i, item) in items.enumerate() {
        let _ = write!(out, "{}{item}", if i == 0 { '\t' } else { ',' });
    }
}

fn write_text(path: &Path, text: Vec<u8>) -> Result<()> {
    let mut out = TextOut::create(path)?;
    out.write_chunks(vec![text])?;
    out.finish()
}
