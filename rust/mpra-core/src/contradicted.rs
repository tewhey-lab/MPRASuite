//! Do the barcodes sit on the right oligos? What the RNA says about that.
//!
//! In a very active oligo nearly every barcode gives much RNA. One with almost none has another oligo, or a reporter that does not work.
//! Its reads in the dictionary cannot show that.

use rayon::prelude::*;
use serde::Serialize;

/// Plasmid reads without which a barcode with little RNA says nothing.
pub const PLASMID_READS: u64 = 8;
/// Barcodes with that many reads without which the RNA of an oligo is not known well enough.
const BARCODES: usize = 30;
/// Very active is an oligo with so many times the activity of a typical one.
const VERY_ACTIVE: f64 = 8.0;
/// Little RNA is less than this share of what is usual for the oligo, as a power of two.
const LITTLE: f32 = 3.0;

/// Reads of barcodes in the plasmid and in the RNA of one cell type.
#[derive(Default)]
pub struct Barcodes {
    /// any number that stands for the oligo
    pub oligo: Vec<u64>,
    pub plasmid: Vec<u32>,
    pub rna: Vec<u32>,
}

#[derive(Serialize, Debug, Default, PartialEq)]
pub struct Contradicted {
    pub very_active_oligos: u64,
    /// their barcodes with [`PLASMID_READS`] or more
    pub barcodes: u64,
    /// those with less than an eighth of the RNA per plasmid read that is usual for the oligo
    pub with_little_rna: u64,
    /// how often random barcodes of the library would have so little RNA in their place
    pub random_with_little_rna: f64,
    /// RNA reads of a typical one of these barcodes
    pub usual_rna_reads: f64,
}

/// A barcode: its oligo, log2 of RNA per plasmid read, and its RNA reads.
type Row = (u64, f32, u32);

fn median(sorted: &[f32]) -> f32 {
    let n = sorted.len();
    (sorted[(n - 1) / 2] + sorted[n / 2]) / 2.0
}

/// `activity`: for an oligo, RNA reads over plasmid reads of all its barcodes, if it has plasmid reads.
pub fn contradicted(barcodes: &Barcodes, activity: impl Fn(u64) -> Option<f64> + Sync) -> Contradicted {
    let ratio = |i: usize| ((f64::from(barcodes.rna[i]) + 1.0) / (f64::from(barcodes.plasmid[i]) + 1.0)).log2() as f32;
    let mut rows: Vec<Row> =
        (0..barcodes.oligo.len()).into_par_iter().map(|i| (barcodes.oligo[i], ratio(i), barcodes.rna[i])).collect();
    rows.par_sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let oligos: Vec<(f64, &[Row])> = rows
        .par_chunk_by(|a, b| a.0 == b.0)
        .filter(|rows| rows.len() >= BARCODES)
        .filter_map(|rows| Some((activity(rows[0].0)?, rows)))
        .collect();
    let mut activities: Vec<f32> = oligos.iter().map(|o| o.0 as f32).collect();
    if activities.is_empty() {
        return Contradicted::default();
    }
    activities.sort_unstable_by(f32::total_cmp);
    let least = VERY_ACTIVE * f64::from(median(&activities));
    // if a typical oligo gives no RNA, nothing says what is very active
    let active: Vec<_> = oligos.into_iter().filter(|o| least > 0.0 && o.0 >= least).map(|o| o.1).collect();
    if active.is_empty() {
        return Contradicted::default();
    }
    let ratios = |rows: &[Row]| rows.iter().map(|r| r.1).collect::<Vec<f32>>();
    let limits: Vec<f32> = active.iter().map(|rows| median(&ratios(rows)) - LITTLE).collect();
    let little = active.iter().zip(&limits).map(|(rows, limit)| rows.partition_point(|r| r.1 < *limit) as u64).sum();
    let mut all = ratios(&rows);
    all.par_sort_unstable_by(f32::total_cmp);
    let below = |limit: &f32| all.partition_point(|r| r < limit) as f64 / all.len() as f64;
    let in_place_of = |(rows, limit): (&&[Row], &f32)| rows.len() as f64 * below(limit);
    let mut reads: Vec<f32> = active.iter().flat_map(|rows| rows.iter().map(|r| r.2 as f32)).collect();
    reads.par_sort_unstable_by(f32::total_cmp);
    Contradicted {
        very_active_oligos: active.len() as u64,
        barcodes: reads.len() as u64,
        with_little_rna: little,
        random_with_little_rna: active.iter().zip(&limits).map(in_place_of).sum::<f64>() / reads.len() as f64,
        usual_rna_reads: f64::from(median(&reads)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 100 typical oligos with 40 barcodes of 10 plasmid and 10 RNA reads each, and one very active oligo with 160 RNA reads per barcode, of
    /// which `odd` barcodes give only 10.
    fn library(odd: usize) -> Contradicted {
        let mut b = Barcodes::default();
        for oligo in 0..101u64 {
            for i in 0..40 {
                b.oligo.push(oligo);
                b.plasmid.push(10);
                b.rna.push(if oligo == 100 && i >= odd { 160 } else { 10 });
            }
        }
        let sum = |o: u64, v: &[u32]| b.oligo.iter().zip(v).filter(|x| *x.0 == o).map(|x| f64::from(*x.1)).sum::<f64>();
        contradicted(&b, |o| Some(sum(o, &b.rna) / sum(o, &b.plasmid)))
    }

    #[test]
    fn barcodes_with_little_rna_in_an_active_oligo() {
        for odd in [0, 1, 10] {
            let found = library(odd);
            assert_eq!((found.very_active_oligos, found.barcodes, found.with_little_rna), (1, 40, odd as u64));
            // all barcodes of the library but the good ones of the active oligo
            let random = (4000 + odd) as f64 / 4040.0;
            assert!((found.random_with_little_rna - random).abs() < 1e-9 && found.usual_rna_reads == 160.0);
        }
    }

    #[test]
    fn nothing_to_judge() {
        assert_eq!(contradicted(&Barcodes::default(), |_| Some(1.0)), Contradicted::default());
        // with 25 of 40 barcodes odd the oligo is not very active any more
        assert_eq!(library(25), Contradicted::default());
    }
}
