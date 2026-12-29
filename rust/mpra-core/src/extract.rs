//! Splitting a merged read into barcode and oligo by its linkers.
//!
//! Oriented read: barcode | linker | oligo (reverse complement) | end linker

use crate::merge::reverse_complement;

/// How many bases after its place a complete linker may still start.
const REACH: usize = 24;
/// The linker is where it should be if it starts at most this many bases before or after its place, to allow for indels in the barcode.
const NEAR: usize = 2;
/// With fewer bases than this before the linker, there is no barcode: the first bases of the read are the linker, and many molecules have the
/// same ones. Nearly all barcodes with 0 to 3 such bases have reads of several oligos (OL26, OL31). With 4 to 7 many have, too, but the
/// others are on the right oligo by their RNA.
const LEAST_BARCODE: usize = 4;
/// So many bases after them have to be those of the linker.
const FIRST: usize = 3;

#[derive(Clone, Debug)]
pub struct ExtractParams {
    pub reverse_read: bool,
    pub barcode_length: usize,
    pub barcode_offset: usize,
    /// Everything between barcode and oligo. Empty: only its ends and its size are known.
    pub linker: Vec<u8>,
    /// Everything after the oligo, or empty.
    pub end_linker: Vec<u8>,
    /// The first bases of the linker, and the last ones.
    pub barcode_link: Vec<u8>,
    pub oligo_link: Vec<u8>,
    /// The first bases after the oligo.
    pub end_oligo_link: Vec<u8>,
    /// Length of everything between barcode and oligo.
    pub barcode_link_size: usize,
    /// Length of everything after the oligo.
    pub end_link_size: usize,
    pub min_sequence: usize,
    pub min_oligo: usize,
    pub max_oligo: usize,
    /// The rules of `pull_barcodes.pl`: the linker must be perfect, and its end is found by its first and last base.
    pub legacy: bool,
    /// Its errors, too: a late linker moves the barcode, and an unrecognised linker end puts the start of the
    /// oligo four bases early.
    pub reproduce_errors: bool,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Reject {
    TooShort,
    /// the linker begins so early that there is hardly any barcode
    ShortBarcode,
    OligoLength,
}

/// Where a linker lies in a read.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Span {
    pub start: usize,
    pub end: usize,
    /// wrong, inserted and missing bases
    pub errors: usize,
}

/// What is cut out of a read besides the oligo.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Cut<'a> {
    pub barcode: &'a [u8],
    /// was the end linker recognised, or the oligo cut by position?
    pub end_linker: bool,
}

/// The best alignment up to some place: its score, where in the read it starts, and its errors.
#[derive(Clone, Copy)]
struct Cell {
    score: i32,
    start: u32,
    errors: u32,
}

impl Cell {
    const NONE: Self = Self { score: i32::MIN / 2, start: 0, errors: 0 };

    fn then(self, score: i32, errors: u32) -> Self {
        Self { score: self.score + score, start: self.start, errors: self.errors + errors }
    }

    fn or(self, other: Self) -> Self {
        if other.score > self.score {
            other
        } else {
            self
        }
    }
}

/// Buffers for [`locate`].
#[derive(Default)]
pub struct Scratch {
    column: Vec<[Cell; 3]>,
    tail: Vec<u8>,
}

pub fn find(hay: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() {
        return None;
    }
    hay.windows(needle.len()).position(|w| w == needle)
}

/// `seq[start..start + len]`, cut at the end of the sequence.
fn window(seq: &[u8], start: usize, len: usize) -> &[u8] {
    let end = (start + len).min(seq.len());
    &seq[start.min(end)..end]
}

fn differences(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(a, b)| a != b).count()
}

/// Errors that a complete linker may have: a fifth of its bases, 8 of 38. In 41 million pieces of real oligos of that length
/// plus [`REACH`], the best place for our linker never had fewer than 9.
fn most_errors(linker: &[u8]) -> usize {
    linker.len().div_ceil(5)
}

/// Where the whole of `linker` fits best into `read`. A base that agrees counts 1, a wrong one -2, an N 0, a gap -3 and -1 for each base
/// after its first. Counting errors alone would not tell where the linker ends: GCAGGTG instead of GCAGTG can be a base too many, or one that is
/// missing before an oligo that starts with TG. If a wrong last base explains a read as well as one too many, it is taken to be wrong. These
/// rules put the end where the oligo starts in 98 to 99.6% of the reads with an imperfect linker (OL26, OL31, OL50); others were no better.
/// `anchored`: the linker has to start with the read.
fn locate(linker: &[u8], read: &[u8], anchored: bool, column: &mut Vec<[Cell; 3]>) -> Span {
    const WRONG: i32 = 2;
    const GAP: i32 = 3;
    const LONGER: i32 = 1;
    let none = Cell::NONE;
    // column[i]: the first i bases of the linker against the read so far, which ends with a pair of aligned bases, with a base that only the
    // read has, or with one that it lacks
    column.clear();
    column.push([Cell { score: 0, start: 0, errors: 0 }, none, none]);
    for i in 1..=linker.len() as u32 {
        column.push([none, none, Cell { score: -(GAP + LONGER * (i as i32 - 1)), start: 0, errors: i }]);
    }
    let mut best = (column[linker.len()][2], 0);
    for (j, &base) in read.iter().enumerate() {
        let mut before = column[0];
        column[0] = if anchored {
            // bases before the linker
            [none, Cell { score: -(GAP + LONGER * j as i32), start: 0, errors: j as u32 + 1 }, none]
        } else {
            [Cell { score: 0, start: j as u32 + 1, errors: 0 }, none, none]
        };
        for (i, &wanted) in linker.iter().enumerate() {
            let (left, up) = (column[i + 1], column[i]);
            let (score, error) = if wanted == base { (1, 0) } else { (if base == b'N' { 0 } else { -WRONG }, 1) };
            let aligned = before[0].or(before[1]).or(before[2]).then(score, error);
            let extra = left[0].then(-GAP, 1).or(left[1].then(-LONGER, 1)).or(left[2].then(-GAP, 1));
            let missing = up[0].then(-GAP, 1).or(up[2].then(-LONGER, 1)).or(up[1].then(-GAP, 1));
            column[i + 1] = [aligned, extra, missing];
            before = left;
        }
        for cell in column[linker.len()] {
            if cell.score > best.0.score {
                best = (cell, j + 1);
            }
        }
    }
    Span { start: best.0.start as usize, end: best.1, errors: best.0.errors as usize }
}

impl ExtractParams {
    pub fn orient(&self, read: &mut [u8]) {
        if self.reverse_read {
            reverse_complement(read);
        }
    }

    pub fn expected_linker(&self) -> usize {
        self.barcode_offset + self.barcode_length
    }

    /// Where the barcode linker may start if only its ends are known.
    pub fn linker_positions(&self) -> std::ops::RangeInclusive<usize> {
        self.expected_linker().saturating_sub(NEAR)..=self.expected_linker() + NEAR
    }

    /// Does the linker start so far from its place that the options cannot be right for this read?
    pub fn is_misplaced(&self, linker: Span) -> bool {
        linker.start.abs_diff(self.expected_linker()) > NEAR
    }

    /// Was only the start of the linker recognised, although all of it is known?
    pub fn is_only_the_start(&self, linker: Span) -> bool {
        !self.linker.is_empty() && linker.errors > most_errors(&self.linker)
    }

    fn linker_errors(&self, read: &[u8], at: usize) -> usize {
        read.get(at..at + self.barcode_link.len()).map_or(usize::MAX, |w| differences(w, &self.barcode_link))
    }

    /// The linker in an oriented read. If all of its bases are known, by all of them. Otherwise, or if that fails, by the first ones: it may
    /// be damaged beyond recognition, or that of another library, which starts and ends in the same way.
    pub fn find_linker(&self, read: &[u8], scratch: &mut Scratch) -> Option<Span> {
        if let Some(span) = self.align_linker(read, scratch) {
            return Some(span);
        }
        let (start, errors) = self.find_linker_start(read)?;
        let errors = if self.linker.is_empty() { errors } else { self.linker.len() };
        Some(Span { errors, ..self.linker_from(read, start) })
    }

    fn align_linker(&self, read: &[u8], scratch: &mut Scratch) -> Option<Span> {
        if self.linker.is_empty() {
            return None;
        }
        let most = most_errors(&self.linker);
        let start = self.expected_linker();
        let end = start + self.linker.len();
        // it nearly always is where it should be
        if let Some(there) = read.get(start..end) {
            let errors = differences(there, &self.linker);
            let ends = there.starts_with(&self.barcode_link) && there.ends_with(&self.oligo_link);
            if ends && errors <= most {
                return Some(Span { start, end, errors });
            }
        }
        let span = locate(&self.linker, window(read, 0, end + REACH + most), false, &mut scratch.column);
        (span.errors <= most && span.start <= start + REACH).then_some(span)
    }

    /// Where the linker should be, for a read that shows nothing of it. If it is not known completely, its last bases may still be there.
    pub fn linker_by_position(&self, read: &[u8]) -> Span {
        let start = self.expected_linker();
        if self.linker.is_empty() {
            self.linker_from(read, start)
        } else {
            Span { start, end: start + self.linker.len(), errors: self.linker.len() }
        }
    }

    /// Position of the first bases of the linker and their errors. Without a perfect place, one with a single error is accepted, the
    /// closest to the expected place first.
    fn find_linker_start(&self, read: &[u8]) -> Option<(usize, usize)> {
        if let Some(p) = self.linker_positions().find(|&p| self.linker_errors(read, p) == 0) {
            return Some((p, 0));
        }
        if self.legacy {
            return None;
        }
        self.linker_positions()
            .filter(|&p| self.linker_errors(read, p) == 1)
            .min_by_key(|p| p.abs_diff(self.expected_linker()))
            .map(|p| (p, 1))
    }

    /// The linker, if it starts here. The oligo starts where it ends; look for its last bases around the expected place.
    pub fn linker_from(&self, read: &[u8], start: usize) -> Span {
        let n = self.oligo_link.len();
        if n == 0 {
            return Span { start, end: start + self.barcode_link_size, errors: 0 };
        }
        let expected_start = (start + self.barcode_link_size).saturating_sub(n);
        let from = expected_start.saturating_sub(4);
        let missing = if self.reproduce_errors { 0 } else { expected_start - from };
        let near = window(read, from, (expected_start - from) + n + 4);
        let shift = if self.legacy {
            find(near, &self.oligo_link).or_else(|| {
                // tolerate errors inside the linker as long as its first and last base are right
                let (first, last) = (self.oligo_link[0], self.oligo_link[n - 1]);
                near.windows(n).position(|w| w[0] == first && w[n - 1] == last && !w[1..n - 1].contains(&b'N'))
            })
        } else {
            // At most one error. The expected place comes first: if the linker has lost or gained a base, there are more.
            let places = near.windows(n).map(|w| differences(w, &self.oligo_link)).enumerate().filter(|&(_, e)| e <= 1);
            places.min_by_key(|&(p, e)| (p != missing, e, p.abs_diff(missing))).map(|(p, _)| p)
        };
        Span { start, end: from + n + shift.unwrap_or(missing), errors: 0 }
    }

    /// Where the oligo ends, and whether that is known from the end linker, which closes the read. Like the linker, it is recognised by all
    /// of its bases or by the first ones.
    fn oligo_end(&self, read: &[u8], scratch: &mut Scratch) -> (usize, bool) {
        if self.end_link_size == 0 {
            return (read.len(), false);
        }
        if let Some(end) = self.align_end_linker(read, scratch) {
            return (end, true);
        }
        let tail = self.end_link_size + 2;
        let span = self.end_oligo_link.len() + 4;
        let shift = read.len().checked_sub(tail).and_then(|s| find(window(read, s, span), &self.end_oligo_link));
        ((read.len() + shift.unwrap_or(2)).saturating_sub(tail), shift.is_some())
    }

    fn align_end_linker(&self, read: &[u8], scratch: &mut Scratch) -> Option<usize> {
        if self.end_linker.is_empty() {
            return None;
        }
        let most = most_errors(&self.end_linker);
        if let Some(expected) = read.len().checked_sub(self.end_linker.len()) {
            let there = &read[expected..];
            if there.starts_with(&self.end_oligo_link) && differences(there, &self.end_linker) <= most {
                return Some(expected);
            }
        }
        // both backwards, from the end of the read
        let Scratch { column, tail } = scratch;
        tail.clear();
        tail.extend(self.end_linker.iter().rev());
        tail.extend(read.iter().rev().take(self.end_linker.len() + most));
        let (linker, near) = tail.split_at(self.end_linker.len());
        let span = locate(linker, near, true, column);
        (span.errors <= most).then(|| read.len() - span.end)
    }

    /// Does the barcode have fewer than [`LEAST_BARCODE`] bases of its own? Where the linker starts does not tell: if its first bases are
    /// missing, it seems to start too early. Its end does: from there backwards, the read must be the linker up to those few bases.
    fn is_mostly_linker(&self, read: &[u8], linker: Span) -> bool {
        let least = LEAST_BARCODE.min(self.barcode_length.saturating_sub(NEAR));
        let end = linker.end.min(self.barcode_offset + self.barcode_length);
        if least == 0 || self.linker.is_empty() || linker.start >= self.barcode_offset + least {
            return false;
        }
        let from = self.barcode_offset + least - 1;
        let Some(rest) = read.get(from..end).filter(|rest| rest.len() >= FIRST) else { return false };
        // a base too many or too few further on in the linker moves it by one
        let place = (self.linker.len() + from) as isize - linker.end as isize;
        let places = (place - 1..=place + 1).filter_map(|p| usize::try_from(p).ok());
        places.filter_map(|p| self.linker.get(p..p + rest.len())).any(|piece| {
            // if the first bases do not fit, they are the barcode's own; later on, one may be misread
            piece[..FIRST] == rest[..FIRST] && differences(piece, rest) <= rest.len() / 10
        })
    }

    /// Barcode and oligo (in reference orientation) given the linker.
    pub fn split<'a>(
        &self, read: &'a [u8], linker: Span, oligo: &mut Vec<u8>, scratch: &mut Scratch,
    ) -> Result<Cut<'a>, Reject> {
        // Tag reads have no linker to align to: their barcode is the first bases, so it is here too.
        // The Perl code took the bases before the linker, which differs when the linker comes late, and
        // such barcodes were never found again in the tag reads.
        let start = match self.reproduce_errors {
            true => linker.start.saturating_sub(self.barcode_length).max(self.barcode_offset),
            false => self.barcode_offset,
        };
        let barcode = window(read, start, self.barcode_length);
        if barcode.len() < self.barcode_length {
            return Err(Reject::TooShort);
        }
        if self.is_mostly_linker(read, linker) {
            return Err(Reject::ShortBarcode);
        }
        let (oligo_end, end_linker) = self.oligo_end(read, scratch);
        let Some(length) = oligo_end.checked_sub(linker.end) else {
            return Err(Reject::OligoLength);
        };
        if length < self.min_oligo || length > self.max_oligo {
            return Err(Reject::OligoLength);
        }
        oligo.clear();
        oligo.extend_from_slice(&read[linker.end..oligo_end]);
        reverse_complement(oligo);
        Ok(Cut { barcode, end_linker })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LINK: &[u8] = b"TCTAGAGGTTCGTCGACGCGATCGCAGGAGCCGCAGTG";
    const END: &[u8] = b"CGTCAAGCGGCCAGTG";
    const BARCODE: &[u8] = b"ACGGTTCAACGGATTACAGG";

    #[derive(Clone, Copy, PartialEq, Debug)]
    enum Version {
        /// version 2
        Whole,
        /// version 2 if only the ends of the linkers are known
        Parts,
        /// the rules of the old script
        Rules,
        /// and its errors as well
        Errors,
    }
    use Version::*;

    fn params(version: Version) -> ExtractParams {
        let whole = |linker: &[u8]| if version == Whole { linker.to_vec() } else { vec![] };
        ExtractParams {
            reverse_read: false,
            barcode_length: 20,
            barcode_offset: 0,
            linker: whole(LINK),
            end_linker: whole(END),
            barcode_link: b"TCTAGA".to_vec(),
            oligo_link: b"AGTG".to_vec(),
            end_oligo_link: b"CGTC".to_vec(),
            barcode_link_size: 38,
            end_link_size: 16,
            min_sequence: 100,
            min_oligo: 50,
            max_oligo: 210,
            legacy: matches!(version, Rules | Errors),
            reproduce_errors: version == Errors,
        }
    }

    /// 60 bases without anything that looks like a linker
    fn oligo() -> Vec<u8> {
        b"GATTACCATGCAATTGCCATACCATTGGAACCTTGGCATTACCGGATATCCAATTGCATA".to_vec()
    }

    fn cut_with_end(p: &ExtractParams, barcode: &[u8], link: &[u8], end: &[u8]) -> Option<(String, bool)> {
        let mut insert = oligo();
        reverse_complement(&mut insert);
        let read = [barcode, link, &insert, end].concat();
        let mut scratch = Scratch::default();
        let linker = p.find_linker(&read, &mut scratch)?;
        let mut found = vec![];
        let cut = p.split(&read, linker, &mut found, &mut scratch).unwrap();
        Some((String::from_utf8(cut.barcode.to_vec()).unwrap(), found == oligo()))
    }

    fn cut(p: &ExtractParams, barcode: &[u8], link: &[u8]) -> Option<(String, bool)> {
        cut_with_end(p, barcode, link, END)
    }

    /// A pseudo-random sequence, different for every seed.
    fn sequence(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 40) as usize & 3]
        };
        (0..n).map(|_| next()).collect()
    }

    #[test]
    fn barcodes_of_unusual_length_match_what_a_tag_read_shows() {
        let bases = b"ACGGTTCAACGGATTACAGGTCAAGTCCATTGACCGTTAACGTTG";
        let tag_read = |n: usize| String::from_utf8([&bases[..n], LINK].concat()[..20].to_vec()).unwrap();
        for n in 18..=22 {
            for version in [Whole, Parts, Rules] {
                assert_eq!(cut(&params(version), &bases[..n], LINK), Some((tag_read(n), true)), "{n}");
            }
            // the Perl code agrees up to 20 bases and shifts longer barcodes
            assert_eq!(cut(&params(Errors), &bases[..n], LINK).unwrap().0 == tag_read(n), n <= 20, "{n}");
        }
        for n in (LEAST_BARCODE..18).chain(23..=20 + REACH) {
            assert_eq!(cut(&params(Whole), &bases[..n], LINK), Some((tag_read(n), true)), "{n}");
        }
        for (n, version) in
            [(21 + REACH, Whole), (17, Parts), (23, Parts), (17, Rules), (23, Rules), (17, Errors), (23, Errors)]
        {
            assert_eq!(cut(&params(version), &bases[..n], LINK), None);
        }
    }

    #[test]
    fn by_its_ends_a_linker_may_have_one_error_at_its_start() {
        let mut link = LINK.to_vec();
        link[2] = b'N';
        assert_eq!(cut(&params(Parts), BARCODE, &link), Some(("ACGGTTCAACGGATTACAGG".into(), true)));
        assert_eq!(cut(&params(Rules), BARCODE, &link), None);
        assert_eq!(cut(&params(Errors), BARCODE, &link), None);
        link[4] = b'C';
        assert_eq!(cut(&params(Parts), BARCODE, &link), None);
        assert_eq!(cut(&params(Whole), BARCODE, &link), Some(("ACGGTTCAACGGATTACAGG".into(), true)));
    }

    #[test]
    fn a_complete_linker_may_have_eight_errors() {
        let mut link = LINK.to_vec();
        for (n, at) in [1, 5, 9, 13, 17, 21, 25, 29, 33].into_iter().enumerate() {
            link[at] = if link[at] == b'A' { b'T' } else { b'A' };
            let found = params(Whole).find_linker(&[BARCODE, &link, &oligo()].concat(), &mut Scratch::default());
            let expected = Span { start: 20, end: 58, errors: n + 1 };
            assert_eq!(found, (n < 8).then_some(expected), "{} errors", n + 1);
        }
    }

    /// Could a wrong base explain it just as well? Then nobody can tell where the oligo starts or ends.
    fn one_wrong_base(seen: &[u8], linker: &[u8]) -> bool {
        differences(seen, linker) <= 1
    }

    #[test]
    fn whichever_base_of_the_linker_is_wrong_the_oligo_is_complete() {
        let mut insert = oligo();
        reverse_complement(&mut insert);
        let (mut complete, mut undecided) = (0, vec![]);
        let mut check = |link: Vec<u8>, what: String| {
            let read = [BARCODE, &link, &insert].concat();
            let (barcode, whole_oligo) = cut(&params(Whole), BARCODE, &link).unwrap();
            assert_eq!(barcode.as_bytes(), &read[..20], "{what}");
            if link.len() != LINK.len() && one_wrong_base(&read[20..58], LINK) {
                undecided.push(what);
            } else {
                assert!(whole_oligo, "{what}");
                complete += 1;
            }
        };
        for at in 0..LINK.len() {
            for base in *b"ACGT" {
                let mut link = LINK.to_vec();
                link[at] = base;
                check(link, format!("{} at {at}", base as char));
                let mut link = LINK.to_vec();
                link.insert(at, base); // for example GCAGGTG instead of GCAGTG
                check(link, format!("{} before {at}", base as char));
            }
            let mut link = LINK.to_vec();
            link.remove(at);
            check(link, format!("without {at}"));
        }
        assert_eq!(
            undecided,
            ["T before 36", "A before 37", "C before 37", "G before 37", "T before 37", "without 37"]
        );
        assert_eq!(complete, 38 * 9 - 6);
    }

    #[test]
    fn whatever_is_wrong_with_the_end_linker_the_oligo_is_complete() {
        let mut insert = oligo();
        reverse_complement(&mut insert);
        let mut undecided = vec![];
        let mut check = |end: Vec<u8>, what: String| {
            let read = [&insert[..], &end].concat();
            if end.len() != END.len() && one_wrong_base(&read[read.len() - END.len()..], END) {
                undecided.push(what);
            } else {
                assert!(cut_with_end(&params(Whole), BARCODE, LINK, &end).unwrap().1, "{what}");
            }
        };
        for at in 0..END.len() {
            for base in *b"ACGT" {
                let mut end = END.to_vec();
                end[at] = base;
                check(end, format!("{} at {at}", base as char));
                let mut end = END.to_vec();
                end.insert(at + 1, base); // the last one behind the end linker
                check(end, format!("{} after {at}", base as char));
            }
            let mut end = END.to_vec();
            end.remove(at);
            check(end, format!("without {at}"));
        }
        assert_eq!(
            undecided,
            ["A after 0", "C after 0", "G after 0", "T after 0", "without 0", "G after 1", "without 1"]
        );
        // something else: cut where the end linker should start
        assert!(cut_with_end(&params(Whole), BARCODE, LINK, b"TTTTTTTTTTTTTTTT").unwrap().1);
    }

    #[test]
    fn bases_that_were_not_read_are_there() {
        for at in 0..LINK.len() - 1 {
            let mut link = LINK.to_vec();
            link[at..at + 2].fill(b'N');
            assert!(cut(&params(Whole), BARCODE, &link).unwrap().1, "{at}");
        }
        for at in 0..END.len() - 1 {
            let mut end = END.to_vec();
            end[at..at + 2].fill(b'N');
            assert!(cut_with_end(&params(Whole), BARCODE, LINK, &end).unwrap().1, "{at}");
        }
        // but they are no evidence for a linker
        assert_eq!(cut(&params(Whole), BARCODE, &[b'N'; 38]), None);
    }

    #[test]
    fn other_sequences_have_no_linker() {
        for seed in 1..=3000 {
            assert_eq!(params(Whole).align_linker(&sequence(seed, 274), &mut Scratch::default()), None, "{seed}");
        }
    }

    /// The best score of the linker against exactly these bases, by the definition, and the fewest errors that go with it.
    fn plain(linker: &[u8], read: &[u8]) -> (i32, i32) {
        let gap = |n: usize| if n == 0 { 0 } else { -3 - (n as i32 - 1) };
        let mut best = vec![vec![(i32::MIN, 0); read.len() + 1]; linker.len() + 1];
        for i in 0..=linker.len() {
            for j in 0..=read.len() {
                let mut options = vec![];
                if (i, j) == (0, 0) {
                    options.push((0, 0));
                }
                if i > 0 && j > 0 {
                    let (score, errors) = best[i - 1][j - 1];
                    options.push(match read[j - 1] {
                        base if base == linker[i - 1] => (score + 1, errors),
                        b'N' => (score, errors - 1),
                        _ => (score - 2, errors - 1),
                    });
                }
                options.extend((1..=i).map(|n| (best[i - n][j].0 + gap(n), best[i - n][j].1 - n as i32)));
                options.extend((1..=j).map(|n| (best[i][j - n].0 + gap(n), best[i][j - n].1 - n as i32)));
                best[i][j] = options.into_iter().max().unwrap();
            }
        }
        let (score, errors) = best[linker.len()][read.len()];
        (score, -errors)
    }

    #[test]
    fn the_place_of_a_linker_is_the_best_there_is() {
        for seed in 1..=120 {
            let linker = sequence(seed, 9);
            let mut read = [sequence(seed + 1000, 4), linker.clone(), sequence(seed + 2000, 5)].concat();
            match seed % 4 {
                0 => read[7] = b'N',
                1 => drop(read.drain(6..6 + seed as usize % 3)),
                2 => read.insert(9, b'A'),
                _ => (),
            }
            for anchored in [false, true] {
                let found = locate(&linker, &read, anchored, &mut vec![]);
                let starts = if anchored { 0..=0 } else { 0..=read.len() };
                let all = starts.flat_map(|a| (a..=read.len()).map(move |b| (a, b)));
                let best = all.map(|(a, b)| plain(&linker, &read[a..b]).0).max().unwrap();
                let (score, fewest) = plain(&linker, &read[found.start..found.end]);
                assert_eq!(score, best, "{seed} {anchored} {found:?}");
                assert!(found.errors as i32 >= fewest, "{seed} {anchored} {found:?}");
            }
        }
    }

    #[test]
    fn an_unrecognised_linker_end_does_not_move_the_oligo() {
        let mut link = LINK.to_vec();
        let n = link.len();
        link[n - 1] = b'C'; // ...AGTG -> ...AGTC
        assert!(cut(&params(Whole), BARCODE, &link).unwrap().1);
        assert!(cut(&params(Parts), BARCODE, &link).unwrap().1);
        assert!(cut(&params(Rules), BARCODE, &link).unwrap().1);
        // whichever base is misread, also if the bases before look like the end of a linker
        for (wrong, base) in [(4, b'C'), (3, b'T'), (2, b'A')] {
            let mut link = [&LINK[..n - 9], b"AGTGC", b"AGTG"].concat();
            link[n - wrong] = base;
            for version in [Parts, Rules] {
                assert!(cut(&params(version), BARCODE, &link).unwrap().1, "{version:?} {wrong}");
            }
        }
        assert!(!cut(&params(Errors), BARCODE, &link).unwrap().1);
    }

    #[test]
    fn any_part_of_the_linker_marks_the_start_of_the_oligo() {
        for n in 4..=20 {
            for version in [Parts, Rules, Errors] {
                let p = ExtractParams { oligo_link: LINK[LINK.len() - n..].to_vec(), ..params(version) };
                assert!(cut(&p, BARCODE, LINK).unwrap().1, "the last {n} bases");
            }
        }
        // a longer barcode linker is no reason to look elsewhere
        let p = ExtractParams { barcode_link: LINK[..14].to_vec(), ..params(Rules) };
        assert!(cut(&p, BARCODE, LINK).unwrap().1);
    }

    #[test]
    fn any_length_of_end_linker_is_removed() {
        for n in [0usize, 4, 10, 16, 18, 20, 30, 40] {
            let tail: Vec<u8> = END.iter().cycle().take(n).copied().collect();
            for version in [Whole, Parts, Rules, Errors] {
                let end_linker = if version == Whole { tail.clone() } else { vec![] };
                let p = ExtractParams { end_link_size: n, end_linker, ..params(version) };
                assert!(cut_with_end(&p, BARCODE, LINK, &tail).unwrap().1, "{version:?}, end linker of {n}");
            }
        }
    }

    #[test]
    fn without_a_linker_the_expected_place_is_cut() {
        let mut insert = oligo();
        reverse_complement(&mut insert);
        // AGTG two bases before its place: a sign of the linker only if the rest of it is not known
        for (version, last, complete) in [
            (Whole, "ACTGCATGAC", true),
            (Parts, "ACTGCATGAC", true),
            (Whole, "ACTGAGTGCC", true),
            (Parts, "ACTGAGTGCC", false),
        ] {
            let read = [BARCODE, &sequence(5, 28), last.as_bytes(), &insert, END].concat();
            let (p, mut scratch, mut found) = (params(version), Scratch::default(), vec![]);
            assert_eq!(p.find_linker(&read, &mut scratch), None);
            let cut = p.split(&read, p.linker_by_position(&read), &mut found, &mut scratch).unwrap();
            assert_eq!((cut.barcode, found == oligo()), (BARCODE, complete), "{version:?} {last}");
        }
    }

    #[test]
    fn a_linker_that_only_starts_and_ends_like_ours_is_found_by_its_ends() {
        let link = [b"TCTAGA", &sequence(8, 28)[..], b"AGTG"].concat();
        let read = [BARCODE, &link, &oligo(), END].concat();
        let (whole, scratch) = (params(Whole), &mut Scratch::default());
        assert_eq!(whole.align_linker(&read, scratch), None);
        let found = whole.find_linker(&read, scratch).unwrap();
        assert_eq!((found.start, found.end), (20, 58));
        assert!(whole.is_only_the_start(found) && !whole.is_misplaced(found));
        for link in [LINK, &link] {
            assert!(cut(&whole, BARCODE, link).unwrap().1);
            assert_eq!(cut(&whole, BARCODE, link), cut(&params(Parts), BARCODE, link));
        }
        let ours = whole.find_linker(&[BARCODE, LINK, &oligo(), END].concat(), scratch).unwrap();
        assert!(!whole.is_only_the_start(ours));
    }

    #[test]
    fn an_end_linker_that_only_starts_like_ours_is_found_by_its_start() {
        for (end, recognised, complete) in [
            (&b"CGTCTTTTTTTTTTTTTT"[..], true, true), // two bases longer than ours
            (b"CGTCTTTTTTTTTT", true, true),          // or shorter
            (b"GGGGGGGGGGGGGGGG", false, true),       // cut by position
            (b"GGGGGGGGGGGGGGGGGGGG", false, false),
        ] {
            let mut insert = oligo();
            reverse_complement(&mut insert);
            let read = [BARCODE, LINK, &insert, end].concat();
            for version in [Whole, Parts] {
                let (p, mut scratch, mut found) = (params(version), Scratch::default(), vec![]);
                let linker = p.find_linker(&read, &mut scratch).unwrap();
                let cut = p.split(&read, linker, &mut found, &mut scratch).unwrap();
                assert_eq!((cut.end_linker, found == oligo()), (recognised, complete), "{version:?} {}", end.len());
            }
        }
    }

    #[test]
    fn a_linker_far_from_its_place_means_wrong_options() {
        let read = [&sequence(3, 21), BARCODE, LINK, &oligo(), END].concat();
        let (mut p, mut scratch) = (params(Whole), Scratch::default());
        let linker = p.find_linker(&read, &mut scratch).unwrap();
        assert!(linker.start == 41 && p.is_misplaced(linker));
        p.barcode_offset = 21;
        let linker = p.find_linker(&read, &mut scratch).unwrap();
        assert!(!p.is_misplaced(linker));
        assert_eq!(p.split(&read, linker, &mut vec![], &mut scratch).unwrap().barcode, BARCODE);
        // a barcode must be there, at least
        p.barcode_offset = read.len() - 10;
        let linker = p.find_linker(&read, &mut scratch).unwrap();
        assert_eq!(p.split(&read, linker, &mut vec![], &mut scratch), Err(Reject::TooShort));
    }

    #[test]
    fn a_barcode_that_is_mostly_linker_is_none() {
        let mut scratch = Scratch::default();
        // If the first bases of the linker are missing, nobody can tell them from the last ones of a barcode that ends in the same way. This
        // one does not
        let own = b"GACCACCAACCGACCAACCGCACCAGACCAACGCACCAGCAAC";
        let mut rejected = |p: &ExtractParams, bases: usize, link: &[u8]| {
            let read = [&sequence(7, 21)[..p.barcode_offset], &own[..bases], link, &oligo(), END].concat();
            let linker = p.find_linker(&read, &mut scratch).unwrap();
            match p.split(&read, linker, &mut vec![], &mut scratch) {
                Ok(cut) => {
                    assert_eq!(cut.barcode, &read[p.barcode_offset..][..p.barcode_length]);
                    false
                }
                Err(reason) => {
                    assert_eq!(reason, Reject::ShortBarcode);
                    true
                }
            }
        };
        let with = |length: usize, offset: usize, link: &[u8]| {
            let (first, last) = (link[..6].to_vec(), link[link.len() - 4..].to_vec());
            ExtractParams {
                barcode_length: length,
                barcode_offset: offset,
                linker: link.to_vec(),
                barcode_link: first,
                oligo_link: last,
                barcode_link_size: link.len(),
                ..params(Whole)
            }
        };
        let mut misread = LINK.to_vec();
        misread[10] = b'A';
        let (longer, shorter) = ([&LINK[..30], b"A", &LINK[30..]].concat(), [&LINK[..30], &LINK[31..]].concat());
        for bases in 0..20 {
            for link in [LINK, &misread, &longer, &shorter, &LINK[3..], &LINK[8..]] {
                assert_eq!(rejected(&params(Whole), bases, link), bases < LEAST_BARCODE, "{bases} {}", link.len());
            }
        }
        // barcodes and linkers of other lengths, also a barcode that would reach beyond the linker into the oligo
        for (length, link) in
            [(20, &LINK[..16]), (30, &LINK[..24]), (42, LINK), (12, LINK), (8, LINK), (20, &LINK[10..30])]
        {
            for (offset, bases) in
                [0, 3, 12].into_iter().flat_map(|offset| (0..length).map(move |bases| (offset, bases)))
            {
                let expected = bases < LEAST_BARCODE;
                assert_eq!(
                    rejected(&with(length, offset, link), bases, link),
                    expected,
                    "{length} {} {offset} {bases}",
                    link.len()
                );
            }
        }
        // short barcodes may lack two bases, like all others
        assert!(rejected(&with(5, 0, LINK), 2, LINK) && !rejected(&with(5, 0, LINK), 3, LINK));
    }

    #[test]
    fn edge_cases_do_not_underflow_or_trim() {
        let mut p = params(Parts);
        p.end_link_size = 0;
        p.end_linker.clear();
        let mut scratch = Scratch::default();
        let read = b"ACGTACGT";
        assert_eq!(p.oligo_end(read, &mut scratch), (read.len(), false));

        // short linker with barcode_link_size < oligo_link.len() + 4
        let mut short_link = params(Parts);
        short_link.barcode_link = b"TC".to_vec();
        short_link.oligo_link = b"AGTG".to_vec();
        short_link.barcode_link_size = 6;
        let span = short_link.linker_from(b"TCAGTGACGT", 0);
        assert_eq!(span.end, 6);

        // read shorter than end_linker does not falsely match on fast path
        let whole = params(Whole);
        assert_eq!(whole.align_end_linker(b"CGTC", &mut scratch), None);
    }
}
