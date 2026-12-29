//! From paired reads to the barcode-oligo dictionary.
//!
//! Every thread takes a batch of read pairs, merges them, splits barcode and oligo, places the oligo
//! and hands the evidence to the [`Dictionary`]. No intermediate files are written.

use crate::align::{
    combine_duplicates, in_thousandths, read_reference, Aligner, Reference, Tag, Worker, AMBIGUOUS, UNMAPPED,
};
use crate::barcode::BarcodeKey;
use crate::dictionary::{Dictionary, Evidence, Resolver, Settings, Similar, Totals};
use crate::extract::{Cut, ExtractParams, Reject, Scratch, Span};
use crate::fastq::{Batch, Reader};
use crate::merge::{Merge, MergeParams, Merger};
use crate::output::TextOut;
use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::{Condvar, Mutex};
use std::time::{Duration, Instant};

const BATCH: usize = 8192;
const PROGRESS_INTERVAL: Duration = Duration::from_secs(60);

/// What to do with a read in which the barcode linker is not recognised.
#[derive(Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum MissingLinker {
    Reject,
    /// Cut it where the linker should be. The OL50 dictionary was made like this, by a version of
    /// `pull_barcodes.pl` that was never published.
    CutByPosition,
    /// Before November 2025 `pull_barcodes.pl` rejected such a read but also kept it, cut at the
    /// linker position of the read before it.
    ReusePrevious,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Options {
    /// Lanes: one entry per file pair.
    pub reads1: Vec<PathBuf>,
    pub reads2: Vec<PathBuf>,
    pub reference: PathBuf,
    pub attributes: Option<PathBuf>,
    pub dictionary: PathBuf,
    pub plothist: PathBuf,
    pub hist: PathBuf,
    /// barcodes of every oligo of the reference, for the quality control
    pub oligos: PathBuf,
    pub threads: usize,

    pub barcode_orientation: u8,
    pub barcode_length: usize,
    pub barcode_offset: usize,
    /// The complete sequences between barcode and oligo and after the oligo. Without them the next five say what is known of them.
    pub linker: String,
    pub end_linker: String,
    pub barcode_link: String,
    pub oligo_link: String,
    pub end_oligo_link: String,
    pub barcode_link_size: usize,
    pub end_link_size: usize,
    pub min_sequence: usize,
    pub min_oligo: usize,
    pub max_oligo: usize,
    pub read_length: f64,
    pub fragment_length: f64,
    pub fragment_sd: f64,
    pub min_overlap: usize,
    pub max_error: f64,
    /// How many reads a second oligo of a barcode may have, as a share of those of the main one, and the same if the two are similar and do not
    /// both match perfectly, see [`Resolver`].
    pub max_second_share: f64,
    pub max_similar_share: f64,
    /// Oligos are similar if at most this fraction of their bases differs.
    pub similar_within: f64,
    pub missing_linker: MissingLinker,
    /// "exact-first" or "minimap2-2.17"
    pub aligner: String,
    /// "cs" or "md"
    pub tag: String,
    /// The rules of the Perl scripts for linkers, and for which oligos are similar, see docs/COMPATIBILITY.md.
    pub legacy_method: bool,
    /// The errors of FLASH2 2.2.00 and of the Perl scripts.
    pub reproduce_errors: bool,
    pub na_parents_are_one_family: bool,

    /// Only report barcodes that start with this sequence.
    #[serde(default)]
    pub barcode_prefix: String,
    /// With `reuse-previous`: list the barcodes that depend on the order of the reads, see
    /// [`Pipeline::note_order_dependence`].
    #[serde(default)]
    pub order_dependent: Option<PathBuf>,
    /// Stop after about this many read pairs per lane (0: all).
    #[serde(default)]
    pub max_pairs: u64,
    /// Distinct imperfect oligo sequences whose alignment is remembered.
    pub cache_entries: usize,
}

#[derive(Default, Serialize)]
pub struct Counts {
    pub pairs: u64,
    pub junk: u64,
    pub not_merged: u64,
    pub merged: u64,
    pub too_short: u64,
    /// rejected because no linker was recognised
    pub no_linker: u64,
    /// rejected because the linker begins so early that there is hardly any barcode
    pub short_barcode: u64,
    // The next five are not categories of their own, just worth watching. These reads were accepted
    /// although the linker has an error,
    pub imperfect_linker: u64,
    /// although only the first bases of the linker were recognised, and the others are known, too,
    pub only_linker_start: u64,
    /// although the linker starts more than two bases from its place,
    pub misplaced_linker: u64,
    /// although no linker was recognised, see [`MissingLinker`],
    pub cut_by_position: u64,
    /// although no end linker was recognised.
    pub no_end_linker: u64,
    pub barcode_with_n: u64,
    pub oligo_length: u64,
    pub outside_prefix: u64,
    /// merged reads that gave a barcode and an oligo
    pub extracted: u64,
    pub unmapped: u64,
    pub ambiguous: u64,
    pub within_error: u64,
    pub above_error: u64,
}

impl Counts {
    fn add(&mut self, o: &Counts) {
        self.pairs += o.pairs;
        self.junk += o.junk;
        self.not_merged += o.not_merged;
        self.merged += o.merged;
        self.too_short += o.too_short;
        self.no_linker += o.no_linker;
        self.short_barcode += o.short_barcode;
        self.imperfect_linker += o.imperfect_linker;
        self.only_linker_start += o.only_linker_start;
        self.misplaced_linker += o.misplaced_linker;
        self.cut_by_position += o.cut_by_position;
        self.no_end_linker += o.no_end_linker;
        self.barcode_with_n += o.barcode_with_n;
        self.oligo_length += o.oligo_length;
        self.outside_prefix += o.outside_prefix;
        self.extracted += o.extracted;
        self.unmapped += o.unmapped;
        self.ambiguous += o.ambiguous;
        self.within_error += o.within_error;
        self.above_error += o.above_error;
    }
}

#[derive(Serialize)]
pub struct Summary {
    pub reads: Counts,
    /// the same for each pair of files
    pub lanes: Vec<Counts>,
    pub dictionary: Totals,
    pub reference_oligos: usize,
    /// oligos merged with another one of the same sequence
    pub duplicate_oligos: usize,
    /// oligos whose reads are rejected because of `min_oligo` and `max_oligo`
    pub oligos_outside_limits: usize,
    pub placed_by_exact_match: u64,
    pub placed_from_cache: u64,
    pub alignments: u64,
    pub seconds: f64,
}

/// Number of the batch, its last linker position, and the reads that need the one before them.
type BatchLinkers = (usize, Option<usize>, Vec<Pending>);

struct Lane {
    source: Mutex<Option<LaneSource>>,
    linkers: Mutex<Vec<BatchLinkers>>,
    counts: Mutex<Counts>,
}

struct LaneSource {
    r1: Reader,
    r2: Reader,
    batches: usize,
}

struct Pending {
    read: Vec<u8>,
    name: Vec<u8>,
}

/// The read name as minimap2 saw it: FLASH2 drops everything after the last '/', the pipeline kept
/// the first word and appended the barcode.
fn read_name(header: &[u8], barcode: &[u8], out: &mut Vec<u8>) {
    out.clear();
    match header.iter().rposition(|&b| b == b'/') {
        // old Illumina style "name/1#index" keeps the index
        Some(p) if header.get(p + 2) == Some(&b'#') => {
            out.extend_from_slice(&header[..p]);
            out.extend_from_slice(&header[p + 2..]);
        }
        Some(p) => out.extend_from_slice(&header[..p]),
        None => out.extend_from_slice(header),
    }
    let end = out.iter().position(u8::is_ascii_whitespace).unwrap_or(out.len());
    out.truncate(end);
    out.push(b'#');
    out.extend_from_slice(barcode);
}

/// Do two headers name the two reads of one fragment? Comments are ignored, and the names may end in
/// 1 and 2 after a separator, with or without an index (`SRR1.5.1`, `name/1`, `name/1#ACGT`).
fn same_fragment(a: &[u8], b: &[u8]) -> bool {
    let name = |h: &[u8]| h.iter().position(u8::is_ascii_whitespace).unwrap_or(h.len());
    let (a, b) = (&a[..name(a)], &b[..name(b)]);
    let mut differ = (0..a.len().min(b.len())).filter(|&i| a[i] != b[i]);
    a.len() == b.len()
        && match (differ.next(), differ.next()) {
            (None, _) => true,
            (Some(i), None) => {
                (a[i], b[i]) == (b'1', b'2')
                    && i > 0
                    && b"/._".contains(&a[i - 1])
                    && a.get(i + 1).is_none_or(|&next| next == b'#')
            }
            _ => false,
        }
}

struct Pipeline<'a, K> {
    options: &'a Options,
    extract: ExtractParams,
    merge: MergeParams,
    reference: &'a Reference,
    dictionary: &'a Dictionary<K>,
    max_error: u16,
}

struct Local<K> {
    merger: Merger,
    worker: Worker,
    merged: Vec<u8>,
    oligo: Vec<u8>,
    name: Vec<u8>,
    evidence: Vec<Evidence<K>>,
    order_dependent: Vec<K>,
    counts: Counts,
    scratch: Scratch,
}

impl<K: BarcodeKey> Pipeline<'_, K> {
    fn local(&self) -> Local<K> {
        Local {
            merger: Merger::new(self.merge),
            worker: Worker::default(),
            merged: vec![],
            oligo: vec![],
            name: vec![],
            evidence: Vec::with_capacity(BATCH),
            order_dependent: vec![],
            counts: Counts::default(),
            scratch: Scratch::default(),
        }
    }

    /// Split a merged read at its linker and record where the oligo belongs.
    fn place(&self, l: &mut Local<K>, read: &[u8], header: &[u8], linker: Span) {
        let Cut { barcode, end_linker } = match self.extract.split(read, linker, &mut l.oligo, &mut l.scratch) {
            Ok(cut) => cut,
            Err(reason) => {
                match reason {
                    Reject::TooShort => l.counts.too_short += 1,
                    Reject::ShortBarcode => l.counts.short_barcode += 1,
                    _ => l.counts.oligo_length += 1,
                }
                return;
            }
        };
        // some libraries have none
        l.counts.no_end_linker += u64::from(!end_linker && self.extract.end_link_size > 0);
        if !self.options.reproduce_errors && barcode.contains(&b'N') {
            l.counts.barcode_with_n += 1;
            return;
        }
        if !barcode.starts_with(self.options.barcode_prefix.as_bytes()) {
            l.counts.outside_prefix += 1;
            return;
        }
        l.counts.extracted += 1;
        read_name(header, barcode, &mut l.name);
        let key = K::pack(barcode);
        let (evidence, counts) = (&mut l.evidence, &mut l.counts);
        self.reference.place(&mut l.worker, &l.oligo, &l.name, |(oligo, alignment)| {
            if oligo == UNMAPPED {
                counts.unmapped += 1;
            } else if alignment.as_ref().is_some_and(|a| a.error > self.max_error) {
                counts.above_error += 1;
            } else if oligo >= AMBIGUOUS {
                counts.ambiguous += 1;
            } else {
                counts.within_error += 1;
            }
            evidence.push(Evidence { barcode: key, oligo, alignment });
        });
    }

    /// A read without linker is cut where the linker of the read before it was. Legacy runs merged
    /// reads with several threads, which shuffles them, so "the read before" is not reproducible there.
    /// Record every barcode such a read can give: a comparison with a legacy dictionary may only
    /// differ at these.
    fn note_order_dependence(&self, l: &mut Local<K>, read: &[u8]) {
        for linker in self.extract.linker_positions() {
            let linker = self.extract.linker_from(read, linker);
            if let Ok(cut) = self.extract.split(read, linker, &mut l.oligo, &mut l.scratch) {
                l.order_dependent.push(K::pack(cut.barcode));
            }
        }
    }

    fn batch(&self, l: &mut Local<K>, a: &Batch, b: &Batch) -> Result<(Option<usize>, Vec<Pending>)> {
        let mut previous: Option<usize> = None;
        let mut pending = vec![];
        let mut read = std::mem::take(&mut l.merged);
        for i in 0..a.len() {
            l.counts.pairs += 1;
            if !same_fragment(a.header(i), b.header(i)) {
                let name = |x: &Batch| String::from_utf8_lossy(x.header(i)).into_owned();
                bail!(
                    "read 1 {:?} is paired with read 2 {:?}: the files are not in the same order, or lanes are \
                     listed in a different order for read 1 and read 2",
                    name(a),
                    name(b)
                );
            }
            let result = l.merger.merge(a.seq(i), a.qual(i), b.seq(i), b.qual(i), &mut read);
            match result.with_context(|| format!("read {}", String::from_utf8_lossy(a.header(i))))? {
                Merge::Junk => l.counts.junk += 1,
                Merge::NoOverlap => l.counts.not_merged += 1,
                Merge::Merged => {
                    l.counts.merged += 1;
                    if read.len() < self.extract.min_sequence {
                        l.counts.too_short += 1;
                        continue;
                    }
                    self.extract.orient(&mut read);
                    if let Some(linker) = self.extract.find_linker(&read, &mut l.scratch) {
                        previous = Some(linker.start);
                        l.counts.imperfect_linker += u64::from(linker.errors > 0);
                        l.counts.only_linker_start += u64::from(self.extract.is_only_the_start(linker));
                        l.counts.misplaced_linker += u64::from(self.extract.is_misplaced(linker));
                        self.place(l, &read, a.header(i), linker);
                        continue;
                    }
                    let rule = self.options.missing_linker;
                    if rule == MissingLinker::Reject {
                        l.counts.no_linker += 1;
                        continue;
                    }
                    l.counts.cut_by_position += 1;
                    match (rule, previous) {
                        (MissingLinker::ReusePrevious, None) => {
                            pending.push(Pending { read: read.clone(), name: a.header(i).to_vec() })
                        }
                        (MissingLinker::ReusePrevious, Some(p)) => {
                            self.place(l, &read, a.header(i), self.extract.linker_from(&read, p))
                        }
                        _ => self.place(l, &read, a.header(i), self.extract.linker_by_position(&read)),
                    }
                    if rule == MissingLinker::ReusePrevious && self.options.order_dependent.is_some() {
                        self.note_order_dependence(l, &read);
                    }
                }
            }
        }
        l.merged = read;
        self.dictionary.add(&mut l.evidence);
        Ok((previous, pending))
    }
}

/// Take the next batch from the first lane that has one, starting at `home`.
fn take(lanes: &[Lane], home: usize, options: &Options) -> Result<Option<(usize, usize, Batch, Batch)>> {
    for k in 0..lanes.len() {
        let i = (home + k) % lanes.len();
        let mut guard = lanes[i].source.lock().unwrap();
        let Some(source) = guard.as_mut() else { continue };
        let done = options.max_pairs > 0 && (source.batches * BATCH) as u64 >= options.max_pairs;
        let (a, b) = if done { (None, None) } else { (source.r1.next_batch()?, source.r2.next_batch()?) };
        match (a, b) {
            (Some(a), Some(b)) if a.len() == b.len() => {
                source.batches += 1;
                return Ok(Some((i, source.batches - 1, a, b)));
            }
            (None, None) => *guard = None,
            _ => bail!(
                "{} and {} have different numbers of reads",
                options.reads1[i].display(),
                options.reads2[i].display()
            ),
        }
    }
    Ok(None)
}

pub fn run(options: &Options) -> Result<Summary> {
    match options.barcode_length {
        0 => bail!("barcode_length must be at least 1"),
        1..=21 => run_with::<u64>(options),
        22..=42 => run_with::<u128>(options),
        n => bail!("barcode_length {n} is not supported (at most 42)"),
    }
}

fn run_with<K: BarcodeKey>(options: &Options) -> Result<Summary> {
    let start = Instant::now();
    if options.reads1.is_empty() || options.reads1.len() != options.reads2.len() {
        bail!("{} read 1 files but {} read 2 files", options.reads1.len(), options.reads2.len());
    }
    let threads = if options.threads == 0 { std::thread::available_parallelism()?.get() } else { options.threads };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
    let bases = |name: &str, s: &str| -> Result<Vec<u8>> {
        if s.len() < 2 || s.bytes().any(|b| !b"ACGT".contains(&b)) {
            bail!("{name} must be at least two bases of ACGT, not {s:?}");
        }
        Ok(s.as_bytes().to_vec())
    };
    // a short sequence would be found anywhere
    let complete = |name: &str, s: &str, least: usize| -> Result<Vec<u8>> {
        if !s.is_empty() && s.len() < least {
            bail!(
                "{name} must be the complete sequence, with at least {least} bases, not {s:?}. For a shorter one give its first and \
                 last bases and its length: barcode_link, oligo_link and barcode_link_size, or end_oligo_link and end_link_size"
            );
        }
        if s.is_empty() {
            Ok(vec![])
        } else {
            bases(name, s)
        }
    };
    let extract = ExtractParams {
        reverse_read: match options.barcode_orientation {
            1 => true,
            2 => false,
            n => bail!("barcode_orientation must be 1 or 2, not {n}"),
        },
        barcode_length: options.barcode_length,
        barcode_offset: options.barcode_offset,
        linker: complete("linker", &options.linker, 16)?,
        end_linker: complete("end_linker", &options.end_linker, 4)?,
        barcode_link: bases("barcode_link", &options.barcode_link)?,
        oligo_link: bases("oligo_link", &options.oligo_link)?,
        end_oligo_link: bases("end_oligo_link", &options.end_oligo_link)?,
        barcode_link_size: options.barcode_link_size,
        end_link_size: options.end_link_size,
        min_sequence: options.min_sequence,
        min_oligo: options.min_oligo,
        max_oligo: options.max_oligo,
        legacy: options.legacy_method,
        reproduce_errors: options.reproduce_errors,
    };
    if options.min_oligo == 0 || options.min_oligo > options.max_oligo {
        bail!("min_oligo ({}) must be between 1 and max_oligo ({})", options.min_oligo, options.max_oligo);
    }
    if options.barcode_link_size < options.barcode_link.len() + 2
        || options.barcode_link_size < options.oligo_link.len()
    {
        bail!("barcode_link_size {} is shorter than the barcode linker itself", options.barcode_link_size);
    }
    let (linker, end) = (&options.linker, &options.end_linker);
    let ends = linker.starts_with(&options.barcode_link) && linker.ends_with(&options.oligo_link);
    if !linker.is_empty() && !(ends && linker.len() == options.barcode_link_size) {
        bail!("linker does not agree with barcode_link, oligo_link and barcode_link_size");
    }
    if !end.is_empty() && !(end.starts_with(&options.end_oligo_link) && end.len() == options.end_link_size) {
        bail!("end_linker does not agree with end_oligo_link and end_link_size");
    }
    let aligner = match options.aligner.as_str() {
        "exact-first" => Aligner::ExactFirst,
        "minimap2-2.17" => Aligner::Legacy,
        other => bail!("aligner must be exact-first or minimap2-2.17, not {other:?}"),
    };
    if options.reproduce_errors && matches!(aligner, Aligner::ExactFirst) {
        bail!("reproduce_errors requires aligner minimap2-2.17");
    }
    let tag = match options.tag.as_str() {
        "cs" => Tag::Cs,
        "md" => Tag::Md,
        other => bail!("tag must be cs or md, not {other:?}"),
    };
    let max_error = in_thousandths("max_error", options.max_error)?;
    let within = in_thousandths("similar_within", options.similar_within)?;
    in_thousandths("max_second_share", options.max_second_share)?;
    in_thousandths("max_similar_share", options.max_similar_share)?;

    let mut oligos = read_reference(&options.reference)?;
    let listed = oligos.len();
    if matches!(aligner, Aligner::ExactFirst) {
        oligos = combine_duplicates(oligos);
    }
    let mut reference = pool.install(|| Reference::new(oligos, tag, aligner, max_error, options.cache_entries))?;
    reference.reproduce_errors = options.reproduce_errors;
    let (similar, similar_limit) = match &options.attributes {
        _ if !options.legacy_method => (Similar::BySequence, options.max_similar_share),
        Some(a) => {
            let (na, errors) = (options.na_parents_are_one_family, options.reproduce_errors);
            (Similar::by_parent(&reference, a, na, errors)?, options.max_similar_share)
        }
        // the old scripts make no difference then; what is similar only matters for the summary
        None => (Similar::BySequence, options.max_second_share),
    };
    let resolver = Resolver { limit: options.max_second_share, similar_limit, similar, within };
    let dictionary: Dictionary<K> =
        Dictionary::new(Settings { max_error, resolver, reproduce_errors: options.reproduce_errors });
    let mut merge = MergeParams::from_library(
        options.read_length,
        options.fragment_length,
        options.fragment_sd,
        options.min_overlap,
    );
    merge.outie_quality_bug = options.reproduce_errors;
    let pipeline = Pipeline { options, extract, merge, reference: &reference, dictionary: &dictionary, max_error };
    let queue = (2 * threads / options.reads1.len()).max(4);
    let lanes: Vec<Lane> = options
        .reads1
        .iter()
        .zip(&options.reads2)
        .map(|(a, b)| Lane {
            source: Mutex::new(Some(LaneSource {
                r1: Reader::new(vec![a.clone()], BATCH, queue),
                r2: Reader::new(vec![b.clone()], BATCH, queue),
                batches: 0,
            })),
            linkers: Mutex::new(vec![]),
            counts: Mutex::default(),
        })
        .collect();

    struct RunningGuard<'a>(&'a Mutex<usize>, &'a Condvar);
    impl Drop for RunningGuard<'_> {
        fn drop(&mut self) {
            let mut n = self.0.lock().unwrap_or_else(|e| e.into_inner());
            *n = n.saturating_sub(1);
            self.1.notify_all();
        }
    }

    let order_dependent = Mutex::new(vec![]);
    let failure: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    let seen = AtomicU64::new(0);
    let (running, stopped) = (Mutex::new(threads), Condvar::new());
    std::thread::scope(|scope| {
        scope.spawn(|| loop {
            let guard = running.lock().unwrap_or_else(|e| e.into_inner());
            let (guard, _) =
                stopped.wait_timeout_while(guard, PROGRESS_INTERVAL, |n| *n > 0).unwrap_or_else(|e| e.into_inner());
            if *guard == 0 {
                break;
            }
            let (n, t) = (seen.load(Relaxed), start.elapsed().as_secs_f64());
            eprintln!("match: {:.1} million read pairs in {t:.0} s", n as f64 / 1e6);
        });
        for t in 0..threads {
            let (lanes, pipeline, failure) = (&lanes, &pipeline, &failure);
            let (seen, running, stopped, order_dependent) = (&seen, &running, &stopped, &order_dependent);
            scope.spawn(move || {
                let _done = RunningGuard(running, stopped);
                let mut local = pipeline.local();
                let work = |local: &mut Local<K>| -> Result<()> {
                    while failure.lock().unwrap().is_none() {
                        let Some((lane, number, a, b)) = take(lanes, t % lanes.len(), pipeline.options)? else {
                            break;
                        };
                        let (last, pending) = pipeline
                            .batch(local, &a, &b)
                            .with_context(|| format!("{}", pipeline.options.reads1[lane].display()))?;
                        seen.fetch_add(a.len() as u64, Relaxed);
                        lanes[lane].counts.lock().unwrap().add(&std::mem::take(&mut local.counts));
                        lanes[lane].linkers.lock().unwrap().push((number, last, pending));
                    }
                    Ok(())
                };
                if let Err(e) = work(&mut local) {
                    failure.lock().unwrap().get_or_insert(e);
                }
                local.order_dependent.sort_unstable();
                local.order_dependent.dedup();
                order_dependent.lock().unwrap().append(&mut local.order_dependent);
            });
        }
    });
    if let Some(e) = failure.into_inner().unwrap() {
        return Err(e);
    }

    // reads that had no linker before them in their batch take it from the batch before
    let mut local = pipeline.local();
    let mut previous = pipeline.extract.expected_linker();
    let mut counts = vec![];
    for lane in lanes {
        let mut batches = lane.linkers.into_inner().unwrap();
        batches.sort_by_key(|b| b.0);
        for (_, last, pending) in batches {
            for p in pending {
                let linker = pipeline.extract.linker_from(&p.read, previous);
                pipeline.place(&mut local, &p.read, &p.name, linker);
            }
            previous = last.unwrap_or(previous);
        }
        counts.push(lane.counts.into_inner().unwrap());
        counts.last_mut().unwrap().add(&std::mem::take(&mut local.counts));
    }
    dictionary.add(&mut local.evidence);
    let mut reads = Counts::default();
    counts.iter().for_each(|c| reads.add(c));

    if let Some(path) = &options.order_dependent {
        let mut barcodes = order_dependent.into_inner().unwrap();
        barcodes.sort_unstable();
        barcodes.dedup();
        let mut out = TextOut::create(path)?;
        let text = |chunk: &[K]| {
            let mut v = Vec::with_capacity(chunk.len() * (options.barcode_length + 1));
            for b in chunk {
                b.unpack_into(&mut v);
                v.push(b'\n');
            }
            v
        };
        out.write_chunks(barcodes.chunks(1 << 20).map(text).collect())?;
        out.finish()?;
    }
    let totals = pool.install(|| {
        dictionary.write(&reference, &options.dictionary, &options.plothist, &options.hist, &options.oligos)
    })?;
    let summary = Summary {
        reads,
        lanes: counts,
        dictionary: totals,
        reference_oligos: reference.oligos.len(),
        duplicate_oligos: listed - reference.oligos.len(),
        oligos_outside_limits: reference
            .oligos
            .iter()
            .filter(|o| !(options.min_oligo..=options.max_oligo).contains(&o.seq.len()))
            .count(),
        placed_by_exact_match: reference.counters.exact.load(Relaxed),
        placed_from_cache: reference.counters.cached.load(Relaxed),
        alignments: reference.counters.aligned.load(Relaxed),
        seconds: start.elapsed().as_secs_f64(),
    };
    pool.install(|| drop(reference));
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_names_follow_flash_and_awk() {
        let name = |h: &str| {
            let mut v = vec![];
            read_name(h.as_bytes(), b"ACGT", &mut v);
            String::from_utf8(v).unwrap()
        };
        assert_eq!(name("A00:1:2 1:N:0:CAT"), "A00:1:2#ACGT");
        assert_eq!(name("A00:1:2/1"), "A00:1:2#ACGT");
        assert_eq!(name("A00:1:2/1#CAT"), "A00:1:2#CAT#ACGT");
        assert_eq!(name("bare"), "bare#ACGT");
    }

    #[test]
    fn mates_are_recognised_by_name() {
        let same = |a: &str, b: &str| same_fragment(a.as_bytes(), b.as_bytes());
        assert!(same("A00:1:2 1:N:0:CAT", "A00:1:2 2:N:0:CAT"));
        assert!(same("A00:1:2/1", "A00:1:2/2"));
        assert!(same("A00:1:2/1#CAT", "A00:1:2/2#CAT"));
        assert!(!same("A00:1:2/1#CAT", "A00:1:2/2#CAG"));
        assert!(!same("A00:1.1:7", "A00:1.2:7"));
        assert!(same("SRR1.5.1 length=151", "SRR1.5.2 length=151"));
        assert!(same("SRR1.5 5/1", "SRR1.5 5/2"));
        assert!(!same("A00:1:21 1:N:0:CAT", "A00:1:22 2:N:0:CAT"));
        assert!(!same("A00:1:2/1", "A00:1:3/2"));
        assert!(!same("SRR1.2 1", "SRR1.3 1"));
    }
}
