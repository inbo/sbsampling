// src/grts.rs — GRTS as a scrambled base-4 van der Corput sequence
//
// Element `i` of the sequence is built in three steps:
//
// 1. Radical inverse in base 4. The base-4 digits of `i` are read from the
//    least significant one: digit 0 is the coarsest quadtree level, digit 1
//    the next level, and so on. This is the reverse hierarchical ordering of
//    GRTS, so any 4^k consecutive indices contain every level-k cell once.
//    The index is a u64, which has exactly 32 base-4 digits: every one of the
//    32 levels reads a real digit of the index.
//
// 2. Nested uniform (Owen) scramble in base 4. At every node of the digit
//    tree an independent uniformly random permutation of {0,1,2,3} is applied
//    to the next digit. The permutation is not stored: it is a pure function
//    of (seed, original digits above the node), obtained by hashing along the
//    path. The sequence is therefore stateless and prefix stable.
//
// 3. Morton decoding. The scrambled digit d = x_bit + 2 * y_bit refines the
//    x and y fixed-point coordinates by one bit per level. With this
//    convention `morton_interleave(x, y)` reproduces the scrambled digit
//    string, and a digit equals the quadrant index of `sobol::split_cell`,
//    so acceptance, warp and routing agree on a full rectangle.
//
// The result is plugged into the shared engine of `sobol.rs` through the
// `Sequence` trait. Everything else (clipping, exact-area quadtree, point
// location, output) is reused unchanged.
//
// The only difference with `sample_sobol()` is the sequence: GRTS stratifies
// the aligned 2^k x 2^k squares only, whereas Sobol (a (0,2)-sequence in base
// 2) stratifies all elementary intervals of equal area.

use crate::rng;
use crate::sobol::{check_seed, sample_from_wkb, Sequence};
use extendr_api::prelude::*;

/// Number of quadtree levels = bits per axis.
const LEVELS: u32 = 32;
/// Base-4 digits of a u64 index. Every level reads a real digit.
const INDEX_DIGITS: u32 = 32;
const _: () = assert!(INDEX_DIGITS == LEVELS);
/// Domain separation so the GRTS tree hash never coincides with other uses
/// of the same seed (ASCII "GRTS", version 1).
const DOMAIN: u64 = 0x4752_5453_0000_0001;
const GOLDEN: u64 = 0x9e37_79b9_7f4a_7c15;

/// All 24 permutations of {0,1,2,3} in lexicographic order.
const PERMS: [[u8; 4]; 24] = [
    [0, 1, 2, 3],
    [0, 1, 3, 2],
    [0, 2, 1, 3],
    [0, 2, 3, 1],
    [0, 3, 1, 2],
    [0, 3, 2, 1],
    [1, 0, 2, 3],
    [1, 0, 3, 2],
    [1, 2, 0, 3],
    [1, 2, 3, 0],
    [1, 3, 0, 2],
    [1, 3, 2, 0],
    [2, 0, 1, 3],
    [2, 0, 3, 1],
    [2, 1, 0, 3],
    [2, 1, 3, 0],
    [2, 3, 0, 1],
    [2, 3, 1, 0],
    [3, 0, 1, 2],
    [3, 0, 2, 1],
    [3, 1, 0, 2],
    [3, 1, 2, 0],
    [3, 2, 0, 1],
    [3, 2, 1, 0],
];

pub(crate) struct GrtsSeq {
    root: u64,
}

impl GrtsSeq {
    pub(crate) fn new(seed: u64) -> Self {
        Self {
            root: rng::mix(seed ^ DOMAIN),
        }
    }

    /// Scrambled base-4 digit string of `index`, coarsest level in the top two
    /// bits (the 1-D GRTS address of the element).
    #[inline]
    fn code(&self, index: u64) -> u64 {
        let mut h = self.root;
        let mut code = 0u64;
        for level in 0..LEVELS {
            let d = (index >> (2 * level)) & 3;
            // Uniform permutation index in 0..24 (multiply-shift; the bias is
            // below 24 / 2^32).
            let p = (((h >> 32) * 24) >> 32) as usize;
            code = (code << 2) | PERMS[p][d as usize] as u64;
            // Descend: the child node is identified by (parent, original digit).
            h = rng::mix(h.wrapping_add(GOLDEN.wrapping_mul(d + 1)));
        }
        code
    }
}

impl Sequence for GrtsSeq {
    /// Ranks and scan counts must stay exactly representable as R doubles.
    const INDEX_LIMIT: u64 = 1 << 53;
    /// A run-time guard, not a hard limit: about 5-10 minutes at a few million
    /// scans per second, which has not been benchmarked yet.
    const MAX_EXPECTED_SCAN: f64 = 1.0e9;

    #[inline]
    fn xy(&self, index: u64) -> (u32, u32) {
        let code = self.code(index);
        let (mut x, mut y) = (0u32, 0u32);
        for level in 0..LEVELS {
            let d = ((code >> (62 - 2 * level)) & 3) as u32;
            x |= (d & 1) << (31 - level);
            y |= (d >> 1) << (31 - level);
        }
        (x, y)
    }
}

/// GRTS-type spatially balanced sample of a polygon (internal C-ABI function).
///
/// Same contract as `sample_sobol_from_wkb`, with the scrambled Sobol sequence
/// replaced by a nested-uniformly scrambled base-4 van der Corput sequence.
/// @noRd
#[extendr]
pub fn sample_grts_from_wkb(
    wkb_bytes: &[u8],
    n: i32,
    seed: f64,
    master_bbox: Robj,
    algorithm: &str,
) -> extendr_api::Result<Robj> {
    let seq = GrtsSeq::new(check_seed(seed)?);
    sample_from_wkb(&seq, wkb_bytes, n, seed, master_bbox, algorithm)
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sobol::morton_interleave;
    use std::collections::HashSet;

    #[test]
    fn perms_are_the_24_distinct_permutations() {
        let mut seen = HashSet::new();
        for p in PERMS {
            let mut s = p;
            s.sort_unstable();
            assert_eq!(s, [0, 1, 2, 3]);
            assert!(seen.insert(p), "duplicate permutation {p:?}");
        }
        assert_eq!(seen.len(), 24);
    }

    // Golden values: if any of these change, every GRTS sample changes.
    // Computed with an independent Python transcription of the algorithm.
    #[test]
    fn codes_are_pinned_for_seed_42() {
        let g = GrtsSeq::new(42);
        assert_eq!(g.code(0), 0x2f9f_3305_8870_4407);
        assert_eq!(g.code(1), 0x588f_076a_8274_e5e7);
        assert_eq!(g.code(2), 0xc62d_9cfe_1dc5_4f46);
        assert_eq!(g.code(3), 0xa0d8_fe20_a3ba_bc28);
    }

    // Indices >= 2^32 read real digits at levels 16..32. The first 16
    // scrambled digits (the top 32 bits) are those of index 0.
    #[test]
    fn codes_are_pinned_beyond_32_bits() {
        let g = GrtsSeq::new(42);
        assert_eq!(g.code(1 << 32), 0x2f9f_3305_f2f6_c351);
        assert_eq!(g.code(1 << 32) >> 32, g.code(0) >> 32);
        assert_eq!(g.code((1 << 40) + 5), 0x658e_8c6d_4a81_a574);
        assert_eq!(g.code((1 << 63) + 1), 0x588f_076a_8274_e5e5);
    }

    /// Nestedness holds at depth: indices that differ only above digit 20
    /// share the 20 coarsest scrambled digits but not the full address.
    #[test]
    fn scramble_is_nested_at_deep_levels() {
        let g = GrtsSeq::new(42);
        let (a, b) = ((1u64 << 44) + 12_345, (3u64 << 44) + 12_345);
        assert_eq!(g.code(a) >> 24, g.code(b) >> 24);
        assert_ne!(g.code(a), g.code(b));
    }

    #[test]
    fn interleaving_xy_reproduces_the_code() {
        let g = GrtsSeq::new(7);
        for i in [
            0u64,
            1,
            2,
            3,
            4,
            17,
            255,
            256,
            65_535,
            1 << 20,
            u32::MAX as u64,
            1 << 40,
        ] {
            let (x, y) = g.xy(i);
            assert_eq!(morton_interleave(x, y), g.code(i), "index {i}");
        }
    }

    /// Hierarchy: indices that share the k lowest base-4 digits share the k
    /// coarsest scrambled digits (they sit in the same level-k cell).
    #[test]
    fn scramble_is_nested() {
        let g = GrtsSeq::new(42);
        for k in 1..=3u32 {
            let m = 4u64.pow(k);
            for a in 0..200u64 {
                for b in 0..200u64 {
                    if a % m == b % m {
                        assert_eq!(g.code(a) >> (64 - 2 * k), g.code(b) >> (64 - 2 * k));
                    }
                }
            }
        }
    }

    /// Any 4^k consecutive indices, not just aligned blocks, hit each of the
    /// 2^k x 2^k cells exactly once.
    #[test]
    fn sliding_windows_stratify_the_grid() {
        let g = GrtsSeq::new(215_215);
        for k in 1..=3u32 {
            let n = 4u64.pow(k);
            // include windows that straddle the 2^32 boundary
            for start in (0..300u64).chain((1u64 << 32) - 150..(1u64 << 32) + 150) {
                let cells: HashSet<(u32, u32)> = (start..start + n)
                    .map(|i| {
                        let (x, y) = g.xy(i);
                        (x >> (32 - k), y >> (32 - k))
                    })
                    .collect();
                assert_eq!(cells.len(), n as usize, "k = {k}, start = {start}");
            }
        }
    }

    #[test]
    fn different_seeds_give_different_sequences() {
        let (a, b) = (GrtsSeq::new(1), GrtsSeq::new(2));
        assert!((0..16u64).any(|i| a.code(i) != b.code(i)));
    }

    /// Roughly uniform over the unit square (sanity check of the scramble).
    #[test]
    fn coordinates_are_roughly_uniform() {
        let g = GrtsSeq::new(3);
        let n = 4096u64;
        let (mut sx, mut sy) = (0.0, 0.0);
        for i in 0..n {
            let (x, y) = g.xy(i);
            sx += x as f64 / 4_294_967_296.0;
            sy += y as f64 / 4_294_967_296.0;
        }
        assert!((sx / n as f64 - 0.5).abs() < 0.01);
        assert!((sy / n as f64 - 0.5).abs() < 0.01);
    }
}

extendr_module! {
    mod grts;
    fn sample_grts_from_wkb;
}
