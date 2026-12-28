//! Barcodes packed into integers whose numeric order is the lexicographic order of the text.
//!
//! Three bits per base (end < A < C < G < N < T), left-aligned: a `u64` holds up to 21 bases and a
//! `u128` up to 42, including barcodes with `N` and barcodes cut short by the end of a read.

use std::hash::Hash;

const CODE: [u8; 256] = {
    let mut t = [4u8; 256]; // anything unexpected is treated as an uncalled base
    t[b'A' as usize] = 1;
    t[b'C' as usize] = 2;
    t[b'G' as usize] = 3;
    t[b'T' as usize] = 5;
    t[b'a' as usize] = 1;
    t[b'c' as usize] = 2;
    t[b'g' as usize] = 3;
    t[b't' as usize] = 5;
    t
};
const BASE: [u8; 8] = [0, b'A', b'C', b'G', b'N', b'T', 0, 0];

pub trait BarcodeKey: Copy + Eq + Ord + Hash + Send + Sync + 'static {
    const MAX_LEN: usize;
    fn pack(seq: &[u8]) -> Self;
    fn unpack_into(self, out: &mut Vec<u8>);
    /// The top `bits` bits: an order-preserving shard number.
    fn prefix(self, bits: u32) -> usize;
    /// A well-mixed 64-bit hash.
    fn mix(self) -> u64;

    fn to_text(self) -> String {
        let mut v = Vec::with_capacity(Self::MAX_LEN);
        self.unpack_into(&mut v);
        String::from_utf8(v).expect("bases are ASCII")
    }
}

macro_rules! impl_key {
    ($t:ty, $max:expr) => {
        impl BarcodeKey for $t {
            const MAX_LEN: usize = $max;

            fn pack(seq: &[u8]) -> Self {
                assert!(seq.len() <= Self::MAX_LEN, "barcode longer than {} bases", Self::MAX_LEN);
                let mut v: $t = 0;
                for &b in seq {
                    v = (v << 3) | CODE[b as usize] as $t;
                }
                // left-align; the topmost bits beyond MAX_LEN * 3 stay zero
                v << (3 * (Self::MAX_LEN - seq.len()))
            }

            fn unpack_into(self, out: &mut Vec<u8>) {
                for i in (0..Self::MAX_LEN).rev() {
                    let c = ((self >> (3 * i)) & 7) as usize;
                    if c == 0 {
                        break;
                    }
                    out.push(BASE[c]);
                }
            }

            fn prefix(self, bits: u32) -> usize {
                (self >> (3 * Self::MAX_LEN as u32 - bits)) as usize
            }

            fn mix(self) -> u64 {
                let x = (self as u128 ^ (self as u128 >> 64)) as u64;
                let x = (x ^ (x >> 32)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                x ^ (x >> 29)
            }
        }
    };
}
impl_key!(u64, 21);
impl_key!(u128, 42);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_and_order() {
        let mut texts = vec!["", "A", "AC", "ACGT", "ACGN", "N", "T", "TTTTTTTTTTTTTTTTTTTT", "ACGTACGTACGTACGTACGTA"];
        for t in &texts {
            assert_eq!(&u64::pack(t.as_bytes()).to_text(), t);
            assert_eq!(&u128::pack(t.as_bytes()).to_text(), t);
        }
        texts.sort();
        let packed: Vec<u64> = texts.iter().map(|t| u64::pack(t.as_bytes())).collect();
        assert!(packed.windows(2).all(|w| w[0] < w[1]));
    }

    #[test]
    fn prefix_preserves_order() {
        let a = u64::pack(b"AACGT").prefix(12);
        let b = u64::pack(b"TACGT").prefix(12);
        assert!(a < b && b < 1 << 12);
    }
}
