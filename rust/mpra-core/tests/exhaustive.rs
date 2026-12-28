//! Does the default aligner find the closest oligo of the whole library? Compared here with an alignment
//! to every oligo, without any shortcut.
//!
//! To run it on real data: MPRA_REFERENCE=oligos.fa.gz MPRA_READS1=r1.fq.gz MPRA_READS2=r2.fq.gz
//! MPRA_READS=3000 cargo test --release --test exhaustive -- --nocapture

use mpra_core::align::{read_reference, thousandths, Aligner, Oligo, Reference, Tag, Worker, AMBIGUOUS, UNMAPPED};
use mpra_core::extract::{ExtractParams, Scratch};
use mpra_core::fastq::Reader;
use mpra_core::merge::{Merge, MergeParams, Merger};
use rayon::prelude::*;
use std::collections::BTreeMap;

/// Costs are kept above errors in one number, so that errors decide between equal costs.
const ONE: u64 = 1 << 16;
const SUBSTITUTION: u64 = 6 * ONE + 1;
const GAP_OPEN: u64 = 5 * ONE;
const GAP_BASE: u64 = ONE + 1;
const LONGEST_GAP: usize = 40;

/// Least cost of aligning the whole sequences, or `None` if it is above `limit`.
fn distance(a: &[u8], b: &[u8], limit: u64) -> Option<u64> {
    const FAR: u64 = u64::MAX / 2;
    if a.len().abs_diff(b.len()) > LONGEST_GAP {
        return None;
    }
    let gap = |n: usize| if n == 0 { 0 } else { GAP_OPEN + n as u64 * GAP_BASE };
    // best: any alignment of the prefixes; skip_a: one that ends in a gap over `a`
    let mut best: Vec<u64> = (0..=b.len()).map(|j| if j <= LONGEST_GAP { gap(j) } else { FAR }).collect();
    let mut skip_a = vec![FAR; b.len() + 1];
    for i in 1..=a.len() {
        let (low, high) = (i.saturating_sub(LONGEST_GAP).max(1), (i + LONGEST_GAP).min(b.len()));
        let mut diagonal = best[low - 1];
        best[low - 1] = if low == 1 && i <= LONGEST_GAP { gap(i) } else { FAR };
        let mut least = best[low - 1];
        let mut skip_b = FAR;
        for j in low..=high {
            let up = if j == i + LONGEST_GAP { FAR } else { best[j] };
            skip_a[j] = (up + GAP_OPEN + GAP_BASE).min(skip_a[j] + GAP_BASE);
            skip_b = (best[j - 1] + GAP_OPEN + GAP_BASE).min(skip_b + GAP_BASE);
            let aligned = diagonal + if a[i - 1] == b[j - 1] { 0 } else { SUBSTITUTION };
            diagonal = best[j];
            best[j] = aligned.min(skip_a[j]).min(skip_b).min(FAR);
            least = least.min(best[j]);
        }
        if least > limit {
            return None;
        }
    }
    (best[b.len()] <= limit).then_some(best[b.len()])
}

/// Outcomes of all reads, and an example of each.
fn compare(oligos: Vec<Oligo>, reads: &[Vec<u8>]) -> BTreeMap<&'static str, (usize, String)> {
    // the default limit of 5% errors, rounded as it is printed
    let close = |errors: usize, size: usize| thousandths(errors as u32, size as u32) <= 50;
    let reference = Reference::new(oligos, Tag::Cs, Aligner::ExactFirst, 50, 0).unwrap();
    let found: Vec<(&'static str, String)> = reads
        .par_iter()
        .map_init(Worker::default, |w, read| {
            // no oligo within the limit of errors can cost more than this
            let most = (0..read.len() + LONGEST_GAP).take_while(|&e| close(e, read.len())).last().unwrap() as u64
                * SUBSTITUTION;
            let mut closest: (u64, Vec<u32>) = (most, vec![]);
            for (i, o) in reference.oligos.iter().enumerate() {
                if let Some(d) = distance(read, &o.seq, closest.0) {
                    if d < closest.0 {
                        closest = (d, vec![]);
                    }
                    closest.1.push(i as u32);
                }
            }
            let (cost, best) = closest;
            let (least, cost) = ((cost % ONE) as usize, cost / ONE);
            let good = best.first().is_some_and(|&b| close(least, reference.oligos[b as usize].seq.len()));
            let mut answer = (UNMAPPED, 1000);
            reference.place(w, read, b"read", |(o, a)| answer = (o, a.map_or(0, |a| a.error)));
            let (oligo, error) = answer;
            let accepted = oligo < AMBIGUOUS && error <= 50;
            let ambiguous = oligo >= AMBIGUOUS && oligo != UNMAPPED;
            let outcome = match best[..] {
                [only] if accepted && oligo == only => "right: the closest oligo",
                [_, _, ..] if ambiguous => "right: several are equally close",
                [_, _, ..] if accepted && best.contains(&oligo) => "one of several equally close",
                _ if !good && !accepted && !ambiguous => "right: nothing is close enough",
                _ if !good => "accepted although nothing is close enough",
                _ if accepted => "another oligo than the closest",
                _ if ambiguous => "called ambiguous although one oligo is closest",
                _ => "rejected although an oligo is close enough",
            };
            let names: Vec<&str> = best.iter().take(4).map(|&b| reference.name(b)).collect();
            let example = format!(
                "{} | cost {cost}, {least} errors: {names:?} | found {} {error}",
                String::from_utf8_lossy(read),
                reference.name(oligo)
            );
            (outcome, example)
        })
        .collect();
    let mut counts = BTreeMap::new();
    for (outcome, example) in found {
        counts.entry(outcome).or_insert((0, example)).0 += 1;
    }
    counts
}

fn share_right(counts: &BTreeMap<&'static str, (usize, String)>) -> f64 {
    let total: usize = counts.values().map(|c| c.0).sum();
    let right: usize = counts.iter().filter(|(k, _)| k.starts_with("right")).map(|(_, c)| c.0).sum();
    for (outcome, (n, example)) in counts {
        println!("{n:>8} {:7.3}%  {outcome}\n                    {example}", 100.0 * *n as f64 / total as f64);
    }
    right as f64 / total as f64
}

struct Random(u64);

impl Random {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 33) as usize % n
    }
    fn sequence(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

const BASES: &[u8] = b"ACGT";

/// Reads of these oligos with up to four errors each, compared among all `seqs`.
fn check(r: &mut Random, sequenced: &[Vec<u8>], others: Vec<Vec<u8>>, reads: usize, least: f64) {
    let reads: Vec<Vec<u8>> = (0..reads)
        .map(|_| {
            let mut s = sequenced[r.below(sequenced.len())].clone();
            for _ in 0..r.below(5) {
                let p = r.below(s.len());
                match r.below(6) {
                    0 => drop(s.drain(p..(p + 1 + r.below(4)).min(s.len()))),
                    1 => s.insert(p, BASES[r.below(4)]),
                    _ => s[p] = BASES[r.below(4)],
                }
            }
            s
        })
        .collect();
    let mut seqs = [sequenced.to_vec(), others].concat();
    seqs.sort();
    seqs.dedup();
    let oligos = seqs.into_iter().enumerate().map(|(i, seq)| Oligo { name: i.to_string(), seq }).collect();
    let right = share_right(&compare(oligos, &reads));
    assert!(right > least, "only {:.2}% right", 100.0 * right);
}

#[test]
fn variants_and_saturation_mutagenesis() {
    let r = &mut Random(42);
    let mut seqs: Vec<Vec<u8>> = vec![];
    for _ in 0..60 {
        // a variant with a neighbour 60 bases away: windows overlap, and one allele has an indel
        let locus = r.sequence(320);
        for start in [0, 60] {
            let reference = locus[start..start + 200].to_vec();
            let mut substituted = reference.clone();
            substituted[100] = BASES[(BASES.iter().position(|b| *b == reference[100]).unwrap() + 1) % 4];
            let mut deleted = reference.clone();
            deleted.drain(120..120 + 1 + r.below(4));
            seqs.extend([reference, substituted, deleted]);
        }
    }
    let parent = r.sequence(200);
    seqs.extend((0..800).map(|i| [&parent[..i / 4], &BASES[i % 4..=i % 4], &parent[i / 4 + 1..]].concat()));
    check(r, &seqs, vec![], 600, 0.99);
}

/// A deletion and an insertion shift all that is between them, so that these mutants do not form one family.
#[test]
fn saturation_with_insertions_and_deletions() {
    let r = &mut Random(1);
    let parent = r.sequence(120);
    let mut seqs = vec![];
    for p in 0..120 {
        seqs.push([&parent[..p], &parent[p + 1..]].concat());
        for b in 0..4 {
            seqs.push([&parent[..p], &BASES[b..=b], &parent[p + 1..]].concat());
            seqs.push([&parent[..p], &BASES[b..=b], &parent[p..]].concat());
        }
    }
    check(r, &seqs, vec![], 300, 0.97);
}

/// What the many relatives share is rare elsewhere, but must not count as a repetitive sequence.
#[test]
fn many_distant_relatives_in_a_library_of_unrelated_oligos() {
    let r = &mut Random(2);
    let parent = r.sequence(200);
    let mut seqs = vec![parent.clone()];
    seqs.extend((0..63).map(|k| [&parent[..3 * k], &r.sequence(11)[..], &parent[3 * k + 11..]].concat()));
    let others = (0..10_000).map(|_| r.sequence(200)).collect();
    check(r, &seqs[..1], [seqs[1..].to_vec(), others].concat(), 150, 0.99);
}

#[test]
fn many_equally_distant_relatives() {
    let r = &mut Random(3);
    let parent = r.sequence(200);
    let mut mutant =
        || parent.iter().map(|&b| if r.below(20) == 0 { BASES[r.below(4)] } else { b }).collect::<Vec<_>>();
    let seqs: Vec<_> = (0..600).map(|_| mutant()).collect();
    check(r, &seqs, vec![], 200, 0.99);
}

#[test]
fn the_closest_oligo_is_found_in_real_data() {
    let Ok(reference) = std::env::var("MPRA_REFERENCE") else { return };
    let path = |name: &str| std::env::var(name).unwrap_or_else(|_| panic!("set {name}")).into();
    let wanted: usize = std::env::var("MPRA_READS").map_or(1000, |n| n.parse().unwrap());
    let oligos = read_reference(std::path::Path::new(&reference)).unwrap();
    let known: std::collections::HashSet<&[u8]> = oligos.iter().map(|o| &o.seq[..]).collect();
    let extract = ExtractParams {
        reverse_read: false,
        barcode_length: 20,
        barcode_offset: 0,
        linker: b"TCTAGAGGTTCGTCGACGCGATCGCAGGAGCCGCAGTG".to_vec(),
        end_linker: b"CGTCAAGCGGCCAGTT".to_vec(),
        barcode_link: b"TCTAGA".to_vec(),
        oligo_link: b"AGTG".to_vec(),
        end_oligo_link: b"CGTC".to_vec(),
        barcode_link_size: 38,
        end_link_size: 16,
        min_sequence: 100,
        min_oligo: 50,
        max_oligo: 210,
        legacy: false,
        reproduce_errors: false,
    };
    let mut merger = Merger::new(MergeParams::from_library(250.0, 274.0, 25.0, 10));
    let (mut r1, mut r2) =
        (Reader::new(vec![path("MPRA_READS1")], 8192, 2), Reader::new(vec![path("MPRA_READS2")], 8192, 2));
    let (mut reads, mut exact, mut merged, mut oligo) = (vec![], 0, vec![], vec![]);
    let mut scratch = Scratch::default();
    'all: while let (Some(a), Some(b)) = (r1.next_batch().unwrap(), r2.next_batch().unwrap()) {
        for i in 0..a.len() {
            if merger.merge(a.seq(i), a.qual(i), b.seq(i), b.qual(i), &mut merged).unwrap() != Merge::Merged {
                continue;
            }
            let Some(linker) = extract.find_linker(&merged, &mut scratch) else { continue };
            if extract.split(&merged, linker, &mut oligo, &mut scratch).is_err() {
                continue;
            }
            if known.contains(&oligo[..]) {
                exact += 1;
            } else {
                reads.push(oligo.clone());
                if reads.len() == wanted {
                    break 'all;
                }
            }
        }
    }
    drop(known);
    println!("{} reads that match no oligo exactly, among {} usable reads", reads.len(), reads.len() + exact);
    share_right(&compare(oligos, &reads));
}
