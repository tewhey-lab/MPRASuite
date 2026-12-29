//! Which oligo does an imperfect sequence belong to? The one it is closest to, with the errors counted
//! over the whole sequence and the whole oligo, see [`Cost`].
//!
//! Libraries contain families of nearly identical oligos: the two alleles of a variant, or thousands of
//! mutants of one element. minimap2 aligns to one representative per family, which shows what gaps there
//! are. The other members are judged by their few differences from the representative, and only those
//! that differ where it matters are looked at, so a large family costs little more than a small one.

use crate::align::Oligo;
use ahash::RandomState;
use hashbrown::HashMap;
use std::ops::Add;

/// Members of a family differ from its representative in at most this many places.
const MAX_DIFFERENCES: usize = 4;
/// Two sequences with at most `MAX_DIFFERENCES` differences agree in at least one of so many blocks.
const BLOCKS: usize = MAX_DIFFERENCES + 1;
/// Sizes of the pieces by which [`join_alike`] finds oligos of the same locus.
const PIECES: [usize; 3] = [40, 20, 10];
/// A piece found in so many unrelated oligos is a constant part of the library.
const UNRELATED: usize = 4;
/// In families larger than this, only matches good enough to be accepted are worth telling apart.
const LARGE_FAMILY: usize = 100;

/// How far a sequence is from an oligo. A substitution costs 6 and a gap 5 plus its length, as in the
/// alignments themselves: a long gap is one event, and more likely than several separate errors. Of equal
/// costs, the one with fewer wrong bases is less.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub struct Cost {
    cost: u32,
    /// substituted, inserted, deleted and unaligned bases
    pub errors: u32,
}

impl Cost {
    pub const MAX: Self = Self { cost: u32::MAX, errors: u32::MAX };

    pub fn substitutions(n: usize) -> Self {
        Self { cost: 6 * n as u32, errors: n as u32 }
    }

    pub fn gap(length: usize) -> Self {
        let n = length as u32;
        Self { cost: if n == 0 { 0 } else { 5 + n }, errors: n }
    }

    /// The end of a sequence and that of the oligo that do not match. They cost as much as two gaps, but it is the same
    /// bases that are wrong.
    pub fn unaligned(query: usize, target: usize) -> Self {
        let (a, b) = (Self::gap(query), Self::gap(target));
        Self { cost: a.cost + b.cost, errors: a.errors.max(b.errors) }
    }
}

impl Add for Cost {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self { cost: self.cost + other.cost, errors: self.errors + other.errors }
    }
}

pub struct Nearest {
    families: Vec<Family>,
    one_off: OneOff,
    /// there is an oligo of another length in its group
    has_gapped: Vec<bool>,
    /// oligos that a read could plausibly come from both of have the same group
    group: Vec<u32>,
}

impl Nearest {
    /// The sequences must all be different.
    pub fn new(oligos: &[Oligo]) -> Self {
        let hasher = RandomState::with_seeds(1, 2, 3, 4);
        let mut groups = Groups::new(oligos.len());
        let families = families(oligos, &hasher, &mut groups);
        join_alike(oligos, &hasher, &mut groups);
        let group = groups.finish();
        let mut several_lengths = vec![false; oligos.len()];
        for (o, &g) in oligos.iter().zip(&group) {
            several_lengths[g as usize] |= o.seq.len() != oligos[g as usize].seq.len();
        }
        let has_gapped = group.iter().map(|&g| several_lengths[g as usize]).collect();
        Self { families, one_off: OneOff::new(oligos), has_gapped, group }
    }

    /// One oligo per family, in the order of the families.
    pub fn representatives(&self) -> Vec<u32> {
        self.families.iter().map(|f| f.members[0].oligo).collect()
    }

    /// The largest number of representatives in one group.
    pub fn most_related(&self) -> usize {
        let mut count = vec![0; self.group.len()];
        self.representatives().iter().for_each(|&i| count[self.group[i as usize] as usize] += 1);
        count.into_iter().max().unwrap_or(0)
    }

    pub fn group(&self, oligo: u32) -> u32 {
        self.group.get(oligo as usize).copied().unwrap_or(u32::MAX)
    }

    pub fn has_gapped(&self, oligo: u32) -> bool {
        self.has_gapped[oligo as usize]
    }

    /// All oligos that differ from `seq` by exactly one substitution.
    pub fn one_off(&self, oligos: &[Oligo], seq: &[u8], found: &mut Vec<u32>) {
        self.one_off.search(oligos, seq, found);
    }

    /// Judge the members of a family by their substitutions with this shape. All else costs the same for each,
    /// `fixed`. Matches with more than `limit` errors will not be accepted.
    #[allow(clippy::too_many_arguments)]
    pub fn offer(
        &self, family: usize, oligos: &[Oligo], seq: &[u8], shape: &Shape, fixed: Cost, limit: usize, number: usize,
        closest: &mut Closest, s: &mut Scratch,
    ) {
        let family = &self.families[family];
        let representative = &oligos[family.members[0].oligo as usize].seq;
        let spare = family.most_differences;
        s.places.clear();
        s.places.resize(representative.len(), Place::Outside);
        let own = shape.survey(seq, representative, spare, &mut s.places, &mut s.tables);
        let total = |substitutions: usize| fixed + Cost::substitutions(substitutions);
        closest.offer(total(own), family.members[0].oligo, number);
        if spare == 0 || total(own.saturating_sub(spare)) > closest.cost {
            return;
        }
        if family.members.len() > LARGE_FAMILY && total(own).errors as usize > limit + spare {
            closest.undecided |= closest.cost == total(own);
            return;
        }

        // A member can only be as good as the representative if it differs where that one does not fit.
        s.stamps.resize(s.stamps.len().max(family.members.len()), 0);
        s.stamp += 1;
        s.candidates.clear();
        for p in (0..representative.len()).filter(|&p| s.places[p] == Place::Open) {
            for &m in family.at(p) {
                if std::mem::replace(&mut s.stamps[m as usize], s.stamp) == s.stamp {
                    continue;
                }
                let mut least = own as i32;
                for d in family.members[m as usize].differences() {
                    least += match s.places[d.at as usize] {
                        Place::Open => -1,
                        Place::Outside => 0,
                        Place::Settled => 1,
                    };
                }
                s.candidates.push((least, m));
            }
        }
        s.candidates.sort_unstable();
        for &(least, m) in &s.candidates {
            let least = total(least.max(0) as usize);
            if least > closest.cost || (least == closest.cost && closest.oligos.len() > 1) {
                break;
            }
            let member = &family.members[m as usize];
            let substitutions = if shape.gaps.is_empty() {
                let effect = |d: &Difference| match s.places[d.at as usize] {
                    Place::Outside => 0,
                    _ => match seq[shape.qs + d.at as usize - shape.start] {
                        b if b == d.base => -1,
                        b if b == representative[d.at as usize] => 1,
                        _ => 0,
                    },
                };
                (own as i32 + member.differences().iter().map(effect).sum::<i32>()) as usize
            } else {
                shape.fit(seq, &oligos[member.oligo as usize].seq, &mut s.opened)
            };
            closest.offer(total(substitutions), member.oligo, number);
        }

        // A member that differs only where the alignment does not reach is as good as the representative.
        // One such tie is enough.
        if closest.cost == total(own) && closest.oligos.len() == 1 {
            let outside = |d: &Difference| s.places[d.at as usize] == Place::Outside;
            let twin = (0..representative.len())
                .filter(|&p| s.places[p] == Place::Outside)
                .flat_map(|p| family.at(p))
                .map(|&m| &family.members[m as usize])
                .find(|m| m.differences().iter().all(outside));
            if let Some(m) = twin {
                closest.offer(total(own), m.oligo, number);
            }
        }
    }
}

/// The closest oligos so far, each with the number of the shape it was judged by.
pub struct Closest {
    pub cost: Cost,
    pub oligos: Vec<(u32, usize)>,
    /// other members of the family were not looked at, because no match is good enough
    undecided: bool,
}

impl Default for Closest {
    fn default() -> Self {
        Self { cost: Cost::MAX, oligos: vec![], undecided: false }
    }
}

impl Closest {
    /// Is there one oligo that is closer than all others?
    pub fn is_unique(&self) -> bool {
        self.oligos.len() == 1 && !self.undecided
    }

    pub fn offer(&mut self, cost: Cost, oligo: u32, number: usize) {
        if cost < self.cost {
            self.cost = cost;
            self.oligos.clear();
            self.undecided = false;
        }
        if cost == self.cost && self.oligos.iter().all(|o| o.0 != oligo) {
            self.oligos.push((oligo, number));
        }
    }
}

/// Buffers for [`Nearest::offer`].
#[derive(Default)]
pub struct Scratch {
    pub opened: Vec<u64>,
    places: Vec<Place>,
    tables: Tables,
    stamps: Vec<u64>,
    stamp: u64,
    candidates: Vec<(i32, u32)>,
}

/// What another base at this place of the representative would do.
#[derive(Clone, Copy, PartialEq)]
enum Place {
    /// not covered by the alignment: nothing
    Outside,
    /// covered, and the bases agree in every good alignment: add an error
    Settled,
    /// it might remove an error
    Open,
}

// --- families -------------------------------------------------------------------------------------

#[derive(Clone, Copy, Default)]
struct Difference {
    at: u32,
    base: u8,
}

struct Member {
    oligo: u32,
    count: u8,
    differences: [Difference; MAX_DIFFERENCES],
}

impl Member {
    /// `None` if there are too many differences.
    fn new(oligo: u32, seq: &[u8], representative: &[u8]) -> Option<Self> {
        let mut m = Self { oligo, count: 0, differences: Default::default() };
        for (at, (&base, _)) in seq.iter().zip(representative).enumerate().filter(|(_, (a, b))| a != b) {
            let at = u32::try_from(at).ok()?;
            *m.differences.get_mut(m.count as usize)? = Difference { at, base };
            m.count += 1;
        }
        Some(m)
    }

    fn differences(&self) -> &[Difference] {
        &self.differences[..self.count as usize]
    }
}

struct Family {
    /// the representative comes first
    members: Vec<Member>,
    most_differences: usize,
    /// `by_place[starts[p]..starts[p + 1]]`: members that differ from the representative at `p`
    starts: Vec<u32>,
    by_place: Vec<u32>,
}

impl Family {
    fn new(length: usize, members: Vec<Member>) -> Self {
        let mut starts = vec![0u32; length + 1];
        for d in members.iter().flat_map(Member::differences) {
            starts[d.at as usize + 1] += 1;
        }
        for p in 0..length {
            starts[p + 1] += starts[p];
        }
        let mut next = starts.clone();
        let mut by_place = vec![0; starts[length] as usize];
        for (i, m) in members.iter().enumerate() {
            for d in m.differences() {
                by_place[next[d.at as usize] as usize] = i as u32;
                next[d.at as usize] += 1;
            }
        }
        let most_differences = members.iter().map(|m| m.count as usize).max().unwrap_or(0);
        Self { members, most_differences, starts, by_place }
    }

    fn at(&self, place: usize) -> &[u32] {
        &self.by_place[self.starts[place] as usize..self.starts[place + 1] as usize]
    }
}

/// For oligos of each length, the places where no base is shared by more than half of them. Constant parts of a
/// library say nothing about who is related to whom.
fn telling_places(oligos: &[Oligo]) -> HashMap<usize, Vec<usize>> {
    let mut counts: HashMap<usize, Vec<[u32; 4]>> = HashMap::new();
    for o in oligos {
        let counts = counts.entry(o.seq.len()).or_insert_with(|| vec![[0; 4]; o.seq.len()]);
        o.seq.iter().zip(counts).for_each(|(b, c)| c[(b >> 1 & 3) as usize] += 1);
    }
    let telling = |c: &[u32; 4]| c.iter().all(|n| 2 * n <= c.iter().sum());
    let places = |c: Vec<[u32; 4]>| {
        let places: Vec<usize> = (0..c.len()).filter(|&p| telling(&c[p])).collect();
        // too few to tell, for example in a library of mutants of one oligo
        if places.len() < 4 * BLOCKS {
            (0..c.len()).collect()
        } else {
            places
        }
    };
    counts.into_iter().map(|(length, c)| (length, places(c))).collect()
}

/// A few bits about each sixteenth of a sequence.
fn digest(seq: &[u8], hasher: &RandomState) -> [u8; 16] {
    std::array::from_fn(|k| hasher.hash_one(&seq[k * seq.len() / 16..(k + 1) * seq.len() / 16]) as u8)
}

/// Every oligo is in the family of at least one representative.
fn families(oligos: &[Oligo], hasher: &RandomState, groups: &mut Groups) -> Vec<Family> {
    let places = telling_places(oligos);
    let key = |seq: &[u8], b: usize| {
        let places = &places[&seq.len()];
        let block = &places[b * places.len() / BLOCKS..(b + 1) * places.len() / BLOCKS];
        hasher.hash_one((seq.len(), b, block.iter().map(|&p| seq[p]).collect::<Vec<u8>>()))
    };
    let digests: Vec<[u8; 16]> = oligos.iter().map(|o| digest(&o.seq, hasher)).collect();
    let mut blocks: HashMap<u64, Vec<u32>> = HashMap::with_capacity(oligos.len());
    for (i, o) in oligos.iter().enumerate() {
        for b in 0..BLOCKS {
            blocks.entry(key(&o.seq, b)).or_default().push(i as u32);
        }
    }
    let mut covered = vec![false; oligos.len()];
    let mut visited = vec![u32::MAX; oligos.len()];
    let mut out = vec![];
    for (i, o) in oligos.iter().enumerate() {
        if covered[i] {
            continue;
        }
        let i = i as u32;
        let mut members = vec![Member { oligo: i, count: 0, differences: Default::default() }];
        visited[i as usize] = i;
        for b in 0..BLOCKS {
            for &c in &blocks[&key(&o.seq, b)] {
                let unlike = digests[c as usize].iter().zip(&digests[i as usize]).filter(|(a, b)| a != b).count();
                if unlike > MAX_DIFFERENCES {
                    continue;
                }
                let other = &oligos[c as usize].seq;
                if std::mem::replace(&mut visited[c as usize], i) == i || other.len() != o.seq.len() {
                    continue;
                }
                if let Some(m) = Member::new(c, other, &o.seq) {
                    groups.join(i, c);
                    covered[c as usize] = true;
                    members.push(m);
                }
            }
        }
        out.push(Family::new(o.seq.len(), members));
    }
    out
}

/// Join oligos from the same locus that differ by more than a few substitutions, for example the alleles of an
/// indel, or distant haplotypes: those that share a piece of sequence at the same place, and most of the rest.
fn join_alike(oligos: &[Oligo], hasher: &RandomState, groups: &mut Groups) {
    // for every piece, one oligo of each group that has it
    let mut seen: HashMap<u64, [u32; UNRELATED]> = HashMap::with_capacity(4 * oligos.len());
    for (i, o) in oligos.iter().enumerate() {
        for piece in pieces(&o.seq) {
            let known = seen.entry(hasher.hash_one(piece)).or_insert([u32::MAX; UNRELATED]);
            let n = known.iter().take_while(|&&k| k != u32::MAX).count();
            if n == UNRELATED {
                continue;
            }
            for &k in &known[..n] {
                if groups.root(k) != groups.root(i as u32) && alike(&oligos[k as usize].seq, &o.seq) {
                    groups.join(k, i as u32);
                }
            }
            if known[..n].iter().all(|&k| groups.root(k) != groups.root(i as u32)) {
                known[n] = i as u32;
            }
        }
    }
}

/// Pieces of the first half by their distance from the start, and of the second half by that from the end. One
/// insertion or deletion leaves those of one half as they are.
fn pieces(seq: &[u8]) -> impl Iterator<Item = (bool, usize, &[u8])> {
    let fitting = |&n: &usize| n <= seq.len() && (n == PIECES[0] || 8 * n > seq.len());
    PIECES.into_iter().filter(fitting).flat_map(move |n| {
        (0..(seq.len() / 2).div_ceil(n)).flat_map(move |k| {
            let (near, far) = (k * n, (k + 1) * n);
            [(false, near, &seq[near..far]), (true, near, &seq[seq.len() - far..seq.len() - near])]
        })
    })
}

/// Does the shorter sequence share two thirds of its six-base words with the longer one?
fn alike(a: &[u8], b: &[u8]) -> bool {
    let words =
        |s: &[u8]| s.windows(6).map(|w| w.iter().fold(0, |x, b| x << 2 | (b >> 1 & 3) as usize)).collect::<Vec<_>>();
    let (short, long) = if a.len() < b.len() { (a, b) } else { (b, a) };
    let mut present = [false; 1 << 12];
    words(long).into_iter().for_each(|w| present[w] = true);
    let short = words(short);
    3 * short.iter().filter(|&&w| present[w]).count() >= 2 * short.len()
}

/// Disjoint sets of oligos.
struct Groups(Vec<u32>);

impl Groups {
    fn new(n: usize) -> Self {
        Self((0..n as u32).collect())
    }

    fn root(&mut self, mut i: u32) -> u32 {
        while self.0[i as usize] != i {
            let up = self.0[self.0[i as usize] as usize];
            self.0[i as usize] = up;
            i = up;
        }
        i
    }

    fn join(&mut self, a: u32, b: u32) {
        let (a, b) = (self.root(a), self.root(b));
        self.0[a.max(b) as usize] = a.min(b);
    }

    fn finish(mut self) -> Vec<u32> {
        (0..self.0.len() as u32).map(|i| self.root(i)).collect()
    }
}

// --- one substitution ----------------------------------------------------------------------------

/// Looks up all sequences one substitution away. The hash of a sequence is the exclusive or of one random
/// number per place and base, so that of a neighbour takes two operations.
struct OneOff {
    keys: Vec<[u64; 5]>,
    table: HashMap<u64, u32, RandomState>,
    /// one bit per hash value modulo its size, to skip most lookups
    filter: Vec<u64>,
}

fn code(base: u8) -> usize {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

impl OneOff {
    fn new(oligos: &[Oligo]) -> Self {
        let longest = oligos.iter().map(|o| o.seq.len()).max().unwrap_or(0);
        let bits = (oligos.len() * 32).next_power_of_two().max(64);
        (1u64..)
            .find_map(|seed| {
                let mut state = seed;
                let mut random = || {
                    // splitmix64
                    state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
                    let mut z = state;
                    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
                    z ^ (z >> 31)
                };
                let keys = (0..=longest).map(|_| std::array::from_fn(|_| random())).collect();
                let table = HashMap::with_capacity_and_hasher(oligos.len(), RandomState::with_seeds(1, 2, 3, 4));
                let mut this = Self { keys, table, filter: vec![0; bits / 64] };
                // different sequences with the same hash are next to impossible, but then try other numbers
                let unique = oligos.iter().enumerate().all(|(i, o)| {
                    let h = this.hash(&o.seq);
                    let bit = h as usize & (bits - 1);
                    this.filter[bit / 64] |= 1 << (bit % 64);
                    match this.table.insert(h, i as u32) {
                        None => true,
                        Some(prev) => {
                            assert!(
                                oligos[prev as usize].seq != o.seq,
                                "OneOff::new requires distinct oligo sequences (duplicate: {} and {})",
                                oligos[prev as usize].name,
                                o.name
                            );
                            false
                        }
                    }
                });
                unique.then_some(this)
            })
            .expect("a seed without collisions")
    }

    fn hash(&self, seq: &[u8]) -> u64 {
        let length = self.keys[seq.len()][0].rotate_left(17);
        seq.iter().zip(&self.keys).fold(length, |h, (&b, k)| h ^ k[code(b)])
    }

    fn search(&self, oligos: &[Oligo], seq: &[u8], found: &mut Vec<u32>) {
        found.clear();
        if seq.len() >= self.keys.len() {
            return;
        }
        let hash = self.hash(seq);
        let mask = self.filter.len() * 64 - 1;
        for (p, (&base, keys)) in seq.iter().zip(&self.keys).enumerate() {
            let without = hash ^ keys[code(base)];
            for (c, key) in keys.iter().enumerate() {
                let h = without ^ key;
                let bit = h as usize & mask;
                if self.filter[bit / 64] >> (bit % 64) & 1 == 0 || c == code(base) {
                    continue;
                }
                if let Some(&i) = self.table.get(&h) {
                    let o = &oligos[i as usize].seq;
                    if o.len() == seq.len() && o[p] != base && o[..p] == seq[..p] && o[p + 1..] == seq[p + 1..] {
                        found.push(i);
                    }
                }
            }
        }
    }
}

// --- alignments with movable gaps ----------------------------------------------------------------

const MATCH: u32 = 7;
const MISMATCH: u32 = 8;

/// The gaps of an alignment without their places: `columns` aligned pairs from (`qs`, `start`), with
/// these gaps somewhere in between, in this order.
pub struct Shape {
    pub qs: usize,
    pub start: usize,
    columns: usize,
    /// (is insertion, length)
    gaps: Vec<(bool, usize)>,
}

#[derive(Default)]
struct Tables {
    forward: Vec<u32>,
    backward: Vec<u32>,
}

impl Shape {
    pub fn new(path: &[u32], qs: usize, start: usize) -> Self {
        let mut shape = Self { qs, start, columns: 0, gaps: vec![] };
        for &op in path {
            let len = (op >> 4) as usize;
            match op & 0xf {
                1 => shape.gaps.push((true, len)),
                2 => shape.gaps.push((false, len)),
                _ => shape.columns += len,
            }
        }
        shape
    }

    /// Both sequences from end to end, with one gap if they differ in length.
    pub fn end_to_end(query: usize, target: usize) -> Self {
        let gaps = if query == target { vec![] } else { vec![(query > target, query.abs_diff(target))] };
        Self { qs: 0, start: 0, columns: query.min(target), gaps }
    }

    pub fn gap_cost(&self) -> Cost {
        self.gaps.iter().fold(Cost::gap(0), |sum, g| sum + Cost::gap(g.1))
    }

    /// Where column 0 would be in query and target if the first 0, 1, ... gaps came before it.
    fn offsets(&self) -> Vec<(usize, usize)> {
        let (mut q, mut t) = (self.qs, self.start);
        let mut from = vec![(q, t)];
        for &(insertion, len) in &self.gaps {
            if insertion {
                q += len;
            } else {
                t += len;
            }
            from.push((q, t));
        }
        from
    }

    /// Fewest mismatches over all places for the gaps. Marks the covered places of the target, and among
    /// them those where the bases differ, or that a gap skips, in an alignment with at most `spare`
    /// mismatches more.
    fn survey(&self, query: &[u8], target: &[u8], spare: usize, places: &mut [Place], t: &mut Tables) -> usize {
        let from = self.offsets();
        let (k, width, columns) = (self.gaps.len(), self.gaps.len() + 1, self.columns);
        places[self.start..from[k].1 + columns].fill(Place::Settled);
        let differs = |j: usize, n: usize| query[from[j].0 + n] != target[from[j].1 + n];
        if k == 0 {
            let mut count = 0;
            for n in (0..columns).filter(|&n| differs(0, n)) {
                places[self.start + n] = Place::Open;
                count += 1;
            }
            return count;
        }

        // forward[n][j]: fewest mismatches in the columns before n if j gaps come before column n
        const NONE: u32 = u32::MAX / 4;
        t.forward.clear();
        t.forward.resize((columns + 1) * width, NONE);
        t.forward[0] = 0;
        for n in 0..=columns {
            for j in 1..=k {
                t.forward[n * width + j] = t.forward[n * width + j].min(t.forward[n * width + j - 1]);
            }
            for j in (0..=k).filter(|_| n < columns) {
                t.forward[(n + 1) * width + j] = t.forward[n * width + j] + u32::from(differs(j, n));
            }
        }
        // backward[n][j]: the same for the columns from n
        t.backward.clear();
        t.backward.resize((columns + 1) * width, 0);
        for n in (0..columns).rev() {
            for j in (0..=k).rev() {
                let here = t.backward[(n + 1) * width + j] + u32::from(differs(j, n));
                t.backward[n * width + j] = if j < k { here.min(t.backward[n * width + j + 1]) } else { here };
            }
        }

        let own = t.forward[columns * width + k];
        let allowed = own + spare as u32;
        for j in 0..=k {
            for n in (0..columns).filter(|&n| differs(j, n)) {
                if t.forward[n * width + j] + 1 + t.backward[(n + 1) * width + j] <= allowed {
                    places[from[j].1 + n] = Place::Open;
                }
            }
            if j < k && !self.gaps[j].0 {
                for n in 0..=columns {
                    if t.forward[n * width + j] + t.backward[n * width + j + 1] <= allowed {
                        let first = from[j].1 + n;
                        places[first..first + self.gaps[j].1].fill(Place::Open);
                    }
                }
            }
        }
        own as usize
    }

    /// Fewest mismatches over all places for the gaps. `opened` stores a multi-word bitset per column
    /// (`words = (k + 1).div_ceil(64)` `u64` words) with bit `j` set for every gap that is best opened
    /// after `n` columns; the earliest place wins a tie.
    pub fn fit(&self, query: &[u8], target: &[u8], opened: &mut Vec<u64>) -> usize {
        let k = self.gaps.len();
        opened.clear();
        if k == 0 {
            let (q, t) = (&query[self.qs..self.qs + self.columns], &target[self.start..self.start + self.columns]);
            return q.iter().zip(t).filter(|(a, b)| a != b).count();
        }
        // state j: the first j gaps are behind us
        let from = self.offsets();
        let words = (k + 1).div_ceil(64);
        opened.resize((self.columns + 1) * words, 0);
        let mut cost = vec![usize::MAX / 2; k + 1];
        cost[0] = 0;
        for n in 0..=self.columns {
            let row = &mut opened[n * words..(n + 1) * words];
            for j in 1..=k {
                if cost[j - 1] < cost[j] {
                    cost[j] = cost[j - 1];
                    row[j / 64] |= 1u64 << (j % 64);
                }
            }
            if n < self.columns {
                for (c, (q, t)) in cost.iter_mut().zip(&from) {
                    *c += (query[q + n] != target[t + n]) as usize;
                }
            }
        }
        cost[k]
    }

    /// The CIGAR operations of the alignment found by [`Shape::fit`].
    pub fn trace(&self, query: &[u8], target: &[u8], opened: &[u64]) -> Vec<u32> {
        // columns before each gap, found from the end
        let k = self.gaps.len();
        let words = (k + 1).div_ceil(64);
        let mut before = vec![0; k];
        let mut n = self.columns;
        for j in (1..=k).rev() {
            while (opened[n * words + j / 64] >> (j % 64)) & 1 == 0 {
                n -= 1;
            }
            before[j - 1] = n;
        }
        let mut ops: Vec<u32> = vec![];
        let mut push = |code: u32, len: usize| match ops.last_mut() {
            Some(last) if *last & 0xf == code => *last += (len as u32) << 4,
            _ => ops.push((len as u32) << 4 | code),
        };
        let (mut q, mut t, mut gap) = (self.qs, self.start, 0);
        for n in 0..=self.columns {
            while gap < self.gaps.len() && before[gap] == n {
                let (insertion, len) = self.gaps[gap];
                push(if insertion { 1 } else { 2 }, len);
                if insertion {
                    q += len;
                } else {
                    t += len;
                }
                gap += 1;
            }
            if n < self.columns {
                push(if query[q] == target[t] { MATCH } else { MISMATCH }, 1);
                (q, t) = (q + 1, t + 1);
            }
        }
        ops
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Random(u64);

    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (self.0 >> 33) as usize % n
        }
        fn base(&mut self) -> u8 {
            b"ACGT"[self.below(4)]
        }
        fn other(&mut self, b: u8) -> u8 {
            loop {
                let x = self.base();
                if x != b {
                    return x;
                }
            }
        }
    }

    /// A parent with single, double and quadruple mutants, and an unrelated oligo.
    fn library(r: &mut Random, length: usize) -> Vec<Oligo> {
        // two letters only in part of it, so that gaps have several good places
        let parent: Vec<u8> = (0..length).map(|i| if i % 40 < 15 { b"AC"[r.below(2)] } else { r.base() }).collect();
        let mut seqs = vec![parent.clone(), (0..length).map(|_| r.base()).collect()];
        for i in 0..60 {
            let mut s = parent.clone();
            for _ in 0..[1, 1, 2, 4][i % 4] {
                let p = r.below(length);
                s[p] = r.other(parent[p]);
            }
            if !seqs.contains(&s) {
                seqs.push(s);
            }
        }
        seqs.into_iter().enumerate().map(|(i, seq)| Oligo { name: i.to_string(), seq }).collect()
    }

    #[test]
    fn members_are_judged_as_if_each_had_been_aligned() {
        let r = &mut Random(7);
        let (mut unique, mut tied) = (0, 0);
        for round in 0..3000 {
            let length = 40 + r.below(40);
            let oligos = library(r, length);
            let nearest = Nearest::new(&oligos);
            let from = r.below(oligos.len());
            let mut read = oligos[from].seq.clone();
            for _ in 0..r.below(4) {
                let p = r.below(read.len());
                read[p] = r.base();
            }
            let mut gaps = vec![];
            for _ in 0..r.below(3) {
                let (p, n) = (r.below(read.len() - 4), 1 + r.below(3));
                if r.below(2) == 0 {
                    read.drain(p..p + n);
                    gaps.push((p, false, n));
                } else {
                    (0..n).for_each(|_| read.insert(p, r.base()));
                    gaps.push((p, true, n));
                }
            }
            gaps.sort();
            let deleted: usize = gaps.iter().filter(|g| !g.1).map(|g| g.2).sum();
            // sometimes leave the ends out
            let clip = if r.below(3) == 0 { r.below(8) } else { 0 };
            let columns = length - deleted - clip;
            let shape = Shape { qs: 0, start: 0, columns, gaps: gaps.iter().map(|g| (g.1, g.2)).collect() };

            let family = &nearest.families[0];
            let mut all = Closest::default();
            let fixed = Cost::gap(3);
            let mut opened = vec![];
            for m in &family.members {
                let substitutions = shape.fit(&read, &oligos[m.oligo as usize].seq, &mut opened);
                all.offer(fixed + Cost::substitutions(substitutions), m.oligo, 0);
            }
            let mut quick = Closest::default();
            nearest.offer(0, &oligos, &read, &shape, fixed, 1000, 0, &mut quick, &mut Scratch::default());
            assert_eq!(quick.cost, all.cost, "round {round}");
            assert_eq!(quick.oligos.len().min(2), all.oligos.len().min(2), "round {round}");
            if let [only] = all.oligos[..] {
                assert_eq!(quick.oligos, [only], "round {round}");
                unique += 1;
            } else {
                assert!(quick.oligos.iter().all(|o| all.oligos.contains(o)), "round {round}");
                tied += 1;
            }
        }
        assert!(unique > 300 && tied > 300, "{unique} unique, {tied} tied");
    }

    #[test]
    fn one_off_finds_every_neighbour_and_nothing_else() {
        let r = &mut Random(3);
        for _ in 0..200 {
            let oligos = library(r, 50);
            let nearest = Nearest::new(&oligos);
            let mut seq = oligos[r.below(oligos.len())].seq.clone();
            let p = r.below(50);
            seq[p] = [b'N', r.base()][r.below(2)];
            let distance = |o: &Oligo| o.seq.iter().zip(&seq).filter(|(a, b)| a != b).count();
            let expected: Vec<u32> = (0..oligos.len() as u32).filter(|&i| distance(&oligos[i as usize]) == 1).collect();
            let mut found = vec![];
            nearest.one_off(&oligos, &seq, &mut found);
            found.sort();
            assert_eq!(found, expected);
        }
    }

    #[test]
    fn groups_join_alleles_of_any_length_but_not_other_loci() {
        let r = &mut Random(5);
        let mut oligos = library(r, 100);
        let mut shorter = oligos[0].seq.clone();
        shorter.drain(50..57);
        oligos.push(Oligo { name: "deletion".into(), seq: shorter });
        let nearest = Nearest::new(&oligos);
        let last = oligos.len() as u32 - 1;
        assert_eq!(nearest.group(0), nearest.group(last));
        assert_eq!(nearest.group(0), nearest.group(5));
        assert_ne!(nearest.group(0), nearest.group(1));
        assert!(nearest.has_gapped(last) && nearest.has_gapped(0) && !nearest.has_gapped(1));
        assert_eq!(nearest.representatives(), [0, 1, last]);
    }

    #[test]
    fn constant_parts_do_not_join_loci() {
        let r = &mut Random(11);
        for (length, constant) in [(200, 40), (200, 60), (150, 30), (60, 15), (40, 10)] {
            let [start, end]: [Vec<u8>; 2] = std::array::from_fn(|_| (0..constant).map(|_| r.base()).collect());
            let mut oligos = vec![Oligo { name: "short".into(), seq: b"ACGTTGCAAC".to_vec() }];
            for locus in 0..300 {
                let middle: Vec<u8> = (0..length - 2 * constant).map(|_| r.base()).collect();
                let at = r.below(middle.len());
                let mut substituted = middle.clone();
                substituted[at] = r.other(middle[at]);
                let mut deleted = middle.clone();
                deleted.remove(at);
                for (allele, m) in [middle, substituted, deleted].into_iter().enumerate() {
                    oligos.push(Oligo { name: format!("{locus}:{allele}"), seq: [&start[..], &m, &end].concat() });
                }
            }
            let nearest = Nearest::new(&oligos);
            for locus in 0..300 {
                let group = [1, 2, 3].map(|i| nearest.group(3 * locus + i));
                assert_eq!(group, [3 * locus + 1; 3], "{length} {constant}");
            }
        }
    }

    #[test]
    fn alleles_of_short_oligos_are_recognised_wherever_the_indel_is() {
        let r = &mut Random(9);
        for length in [30, 50, 61] {
            for at in 0..length - 1 {
                let long: Vec<u8> = (0..length).map(|_| r.base()).collect();
                let mut short = long.clone();
                short.remove(at);
                let oligo = |name: &str, seq| Oligo { name: name.into(), seq };
                let nearest = Nearest::new(&[oligo("long", long), oligo("short", short)]);
                assert!(nearest.has_gapped(0) && nearest.group(0) == nearest.group(1), "{length} {at}");
            }
        }
    }

    #[test]
    fn shape_fit_and_trace_handles_more_than_63_gaps() {
        let gaps = 70usize;
        let mut cigar = Vec::new();
        let mut query = Vec::new();
        let mut target = Vec::new();
        for i in 0..gaps {
            let base = b"ACGT"[i % 4];
            query.push(base);
            target.push(base);
            cigar.push((1 << 4) | 7); // 1=
            query.push(b'T');
            cigar.push((1 << 4) | 1); // 1I
        }
        query.push(b'A');
        target.push(b'A');
        cigar.push((1 << 4) | 7);
        let shape = Shape::new(&cigar, 0, 0);
        let mut opened = Vec::new();
        let mismatches = shape.fit(&query, &target, &mut opened);
        assert_eq!(mismatches, 0);
        let ops = shape.trace(&query, &target, &opened);
        let ins: u32 = ops.iter().filter(|&&op| op & 0xf == 1).map(|&op| op >> 4).sum();
        assert_eq!(ins as usize, gaps);
    }
}
