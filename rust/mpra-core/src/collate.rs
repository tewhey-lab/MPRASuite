//! String order of glibc's `en_US.UTF-8` (2.28 and later) for ASCII text.
//!
//! The legacy pipeline sorted its alignments with GNU `sort` in this locale, and that order decides
//! which of several equally good alignments is reported for a barcode. R's `order()` and `merge()`
//! use the same order. Punctuation is ignored at the first three levels and decides at the fourth.
//!
//! At level 2 punctuation and digits are scanned backwards. glibc implements that scan as a state
//! machine that revisits characters when runs of ignored ones occur, so level 2 is not simply "all
//! equal" for ASCII. The machine is reproduced here; the unit test compares with GNU sort.

use std::cmp::Ordering;

/// Weights at the four levels; 0 means ignored at that level.
fn weights(c: u8) -> [u32; 4] {
    match c {
        b'0'..=b'9' => [10 + u32::from(c), 1, 1, 200 + u32::from(c)],
        b'a'..=b'z' => [100 + u32::from(c), 1, 1, 400 + u32::from(c)],
        b'A'..=b'Z' => [100 + u32::from(c.to_ascii_lowercase()), 1, 2, 700 + u32::from(c)],
        b'$' => [1, 1, 1, 199],
        _ => [0, 0, 0, 1 + u32::from(c)],
    }
}

struct Scan<'a> {
    text: &'a [u8],
    level: usize,
    next: usize,
    /// characters taken so far
    taken: usize,
    count: usize,
    /// a pending backward run: positions `stop..run` counted in characters, starting at `run_start`
    stop: Option<usize>,
    run: usize,
    run_start: usize,
    current: u8,
    saved: u8,
}

impl<'a> Scan<'a> {
    fn new(text: &'a [u8], level: usize, taken: usize) -> Self {
        Self { text, level, next: 0, taken, count: 0, stop: None, run: 0, run_start: 0, current: 0, saved: 0 }
    }

    /// Weight of the next character that counts at this level (0 at the end) and the number of
    /// characters visited to find it.
    fn advance(&mut self) -> (u32, usize) {
        let mut visited = 0;
        loop {
            visited += 1;
            if let Some(stop) = self.stop {
                if self.run == stop {
                    if self.count >= self.taken {
                        return (0, visited);
                    }
                    self.current = self.saved;
                    self.stop = None;
                } else {
                    self.current = self.text[self.run_start + (self.run - stop) - 1];
                    self.run -= 1;
                }
            } else {
                let stop = self.taken;
                let start = self.next;
                let mut previous = self.current;
                while self.next < self.text.len() {
                    previous = self.current;
                    self.current = self.text[self.next];
                    self.next += 1;
                    self.count = self.taken;
                    self.taken += 1;
                    let backward = self.level == 1 && !self.current.is_ascii_alphabetic();
                    if !backward {
                        break;
                    }
                    self.count += 1;
                }
                if stop >= self.count {
                    if self.count == self.taken || stop > self.count {
                        return (0, visited);
                    }
                } else {
                    self.stop = Some(stop);
                    self.run_start = start;
                    self.run = self.count;
                    if self.taken > self.count {
                        self.run -= 1;
                        self.saved = self.current;
                        self.current = previous;
                    }
                    if self.run > stop {
                        self.run -= 1;
                    }
                }
            }
            let w = weights(self.current)[self.level];
            if w != 0 {
                return (w, visited);
            }
        }
    }
}

pub fn cmp_en_us(a: &[u8], b: &[u8]) -> Ordering {
    if a == b {
        return Ordering::Equal;
    }
    if a.is_empty() || b.is_empty() {
        return a.len().cmp(&b.len());
    }
    let (mut taken_a, mut taken_b) = (0, 0);
    for level in 0..4 {
        let (mut x, mut y) = (Scan::new(a, level, taken_a), Scan::new(b, level, taken_b));
        loop {
            let ((wx, vx), (wy, vy)) = (x.advance(), y.advance());
            if wx == 0 && wy == 0 {
                break;
            }
            let order = if wx == 0 || wy == 0 {
                wx.cmp(&wy)
            } else if level == 3 {
                vx.cmp(&vy).then(wx.cmp(&wy))
            } else {
                wx.cmp(&wy)
            };
            if order.is_ne() {
                return order;
            }
        }
        (taken_a, taken_b) = (x.taken, y.taken);
    }
    a.cmp(b)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Lines written by `LC_ALL=en_US.UTF-8 sort` (GNU coreutils 8.32, glibc 2.34).
    const SORTED: &str = include_str!("../testdata/en_us_sorted.txt");

    #[test]
    fn matches_gnu_sort() {
        let lines: Vec<&str> = SORTED.split_terminator('\n').collect();
        assert!(lines.len() > 5000);
        for w in lines.windows(2) {
            assert_ne!(cmp_en_us(w[0].as_bytes(), w[1].as_bytes()), Ordering::Greater, "{w:?}");
        }
        let mut shuffled = lines.clone();
        shuffled.sort(); // byte order
        shuffled.sort_by(|a, b| cmp_en_us(a.as_bytes(), b.as_bytes()));
        assert_eq!(shuffled, lines);
    }
}
