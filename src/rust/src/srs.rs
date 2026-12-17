// src/srs.rs — i.i.d. uniform sampling of a polygon (SRS benchmark)
//
// A simple random sample (SRS) of a continuous domain is n independent points
// drawn uniformly with respect to area. This module supplies exactly that, as
// one more `Sequence` for the shared engine of `sobol.rs`: element `i` is a
// pair (x, y) of independent uniform 32-bit fixed-point numbers.
//
// Because the engine only consumes that pair, all of its machinery is reused
// unchanged, and the i.i.d. sample lives on the *same* authalic plane
// (lon, sin(beta)) with the same exact clipped areas as the Sobol and GRTS
// samplers. A difference in estimator variance between designs is therefore
// attributable to the sequence alone, not to the area measure, the clipping or
// the rejection scheme.
//
// * routing:    the pair is Morton-interleaved into one uniform 64-bit word,
//               u = top 53 bits / 2^53, and u * area picks the location through
//               the exact-area quadtree. Zero rejection, exactly n points.
// * acceptance: candidates are scanned in index order and kept when inside the
//               polygon. With a `master_bbox` this is a master sample: points
//               in the intersection of two polygons share index and location.
// * warp:       valid (the Rosenblatt transform of i.i.d. input is i.i.d.), but
//               it has no advantage over routing for unstructured input.
//
// The generator is stateless: element `i` is the i-th output of a SplitMix64
// stream, computed by random access. Prefix stability is therefore exact (the
// first n1 of n2 elements are the n1-element sample) and the stream does not
// depend on n.

use crate::rng;
use crate::sobol::{check_seed, sample_from_wkb, Sequence};
use extendr_api::prelude::*;

/// Domain separation, so that the SRS stream of seed `s` never coincides with
/// the Sobol scrambles (`rng::seeded_rng(s)`) or the GRTS tree hash of the same
/// seed (ASCII "SRS", version 1).
const DOMAIN: u64 = 0x5352_5300_0000_0001;
/// SplitMix64 increment (2^64 / golden ratio, odd).
const GOLDEN: u64 = 0x9e37_79b9_7f4a_7c15;

pub(crate) struct IidSeq {
    key: u64,
}

impl IidSeq {
    pub(crate) fn new(seed: u64) -> Self {
        Self {
            key: rng::mix(seed ^ DOMAIN),
        }
    }

    /// Element `index` of the SplitMix64 stream started at `key`: the finalizer
    /// applied to `key + (index + 1) * GOLDEN`. `rng::mix` adds one GOLDEN
    /// itself, so the stream position is `index`. Random access, no state.
    ///
    /// Streams of different seeds are shifted copies of one another, with a
    /// shift that is a uniformly distributed 64-bit number (the keys are mixed),
    /// so two seeds overlap in about 2n / 2^64 of their first n elements.
    #[inline]
    fn word(&self, index: u64) -> u64 {
        rng::mix(self.key.wrapping_add(GOLDEN.wrapping_mul(index)))
    }
}

impl Sequence for IidSeq {
    /// Ranks and scan counts must stay exactly representable as R doubles.
    const INDEX_LIMIT: u64 = 1 << 53;
    /// Same cost guard as the other sequences (about 2 minutes of scanning).
    const MAX_EXPECTED_SCAN: f64 = 1.0e9;

    #[inline]
    fn xy(&self, index: u64) -> (u32, u32) {
        let w = self.word(index);
        ((w >> 32) as u32, w as u32)
    }
}

/// Simple random sample (i.i.d. uniform by area) of a polygon (internal C-ABI
/// function).
///
/// Same contract as `sample_sobol_from_wkb`, with the scrambled Sobol sequence
/// replaced by an i.i.d. stream.
/// @noRd
#[extendr]
pub fn sample_srs_from_wkb(
    wkb_bytes: &[u8],
    n: i32,
    seed: f64,
    master_bbox: Robj,
    algorithm: &str,
) -> extendr_api::Result<Robj> {
    let seq = IidSeq::new(check_seed(seed)?);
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

    // Golden values: if any of these change, every SRS sample changes.
    // Computed with an independent Python transcription (SplitMix64 stream
    // started at mix(42 ^ DOMAIN)).
    #[test]
    fn words_are_pinned_for_seed_42() {
        let s = IidSeq::new(42);
        assert_eq!(s.key, 0x3b2c_ea3a_3f87_b436);
        assert_eq!(s.word(0), 0x6a08_bf13_5d4f_daaf);
        assert_eq!(s.word(1), 0x3785_c662_bd49_a446);
        assert_eq!(s.word(2), 0x0ece_02f0_29b9_d6a9);
        assert_eq!(s.word(3), 0xaeeb_eb22_169a_766c);
        assert_eq!(s.word(1 << 32), 0xd699_e5d0_7e11_4d87);
        assert_eq!(s.word((1 << 53) - 1), 0x6b51_404e_d9c7_bd12);
    }

    #[test]
    fn xy_splits_the_word_into_high_and_low_halves() {
        let s = IidSeq::new(42);
        assert_eq!(s.xy(0), (0x6a08_bf13, 0x5d4f_daaf));
        assert_eq!(s.xy(1), (0x3785_c662, 0xbd49_a446));
    }

    /// Random access: an element does not depend on which others are drawn, so
    /// the first n1 elements of any longer run are the n1-element run.
    #[test]
    fn stream_is_stateless_and_prefix_stable() {
        let s = IidSeq::new(7);
        let long: Vec<_> = (0..200u64).map(|i| s.xy(i)).collect();
        let short: Vec<_> = (0..100u64).map(|i| s.xy(i)).collect();
        let rev: Vec<_> = (0..100u64).rev().map(|i| s.xy(i)).collect();
        assert_eq!(&long[..100], &short[..]);
        assert_eq!(short, rev.into_iter().rev().collect::<Vec<_>>());
    }

    #[test]
    fn different_seeds_give_disjoint_streams() {
        let mut seen = HashSet::new();
        for seed in 0..8u64 {
            let s = IidSeq::new(seed);
            for i in 0..2000u64 {
                assert!(seen.insert(s.word(i)), "seed {seed} index {i} repeats");
            }
        }
    }

    #[test]
    fn stream_is_not_the_sobol_scramble_stream() {
        // dim_seeds / seeded_rng(seed) must not be reused as the SRS key.
        for seed in [0u64, 1, 42] {
            assert_ne!(IidSeq::new(seed).key, rng::mix(seed));
            assert_ne!(IidSeq::new(seed).key, seed);
        }
    }

    /// Both coordinates are uniform and independent: chi-square on a 16 x 16
    /// grid of the top 4 bits of x and y. Seed and size are fixed, so the test
    /// is deterministic; the threshold is ~6 sd above the mean (df = 255).
    #[test]
    fn xy_is_uniform_on_the_unit_square() {
        let s = IidSeq::new(42);
        let n = 1u64 << 20;
        let mut bins = [0u64; 256];
        for i in 0..n {
            let (x, y) = s.xy(i);
            bins[((x >> 28) * 16 + (y >> 28)) as usize] += 1;
        }
        let e = n as f64 / 256.0;
        let chi2: f64 = bins.iter().map(|&b| (b as f64 - e).powi(2) / e).sum();
        assert!(
            chi2 < 255.0 + 6.0 * (2.0f64 * 255.0).sqrt(),
            "chi2 = {chi2}"
        );
    }

    /// Routing consumes the Morton interleave of (x, y), a bit permutation of
    /// one 64-bit word; its top 53 bits must be uniform on [0, 1).
    #[test]
    fn routing_offsets_are_uniform() {
        let s = IidSeq::new(42);
        let n = 1u64 << 20;
        let mut bins = [0u64; 256];
        for i in 0..n {
            let (x, y) = s.xy(i);
            let u = (morton_interleave(x, y) >> 11) as f64 / (1u64 << 53) as f64;
            assert!((0.0..1.0).contains(&u));
            bins[(u * 256.0) as usize] += 1;
        }
        let e = n as f64 / 256.0;
        let chi2: f64 = bins.iter().map(|&b| (b as f64 - e).powi(2) / e).sum();
        assert!(
            chi2 < 255.0 + 6.0 * (2.0f64 * 255.0).sqrt(),
            "chi2 = {chi2}"
        );
    }
}

extendr_module! {
    mod srs;
    fn sample_srs_from_wkb;
}
