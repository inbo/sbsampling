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
// Acceptance sampling can skip most of the sequence. The cell at level k is
// fixed by the k lowest base-4 digits of the index, i.e. by `i mod 4^k`, so
// for a small polygon only the residues whose level-k cell meets the polygon's
// bounding box can ever be accepted. `index_plan` enumerates those residues by
// walking the digit tree; the scan then visits `pass * 4^k + r` only. The
// accepted points and ranks are identical to a scan of every index. (Sobol has
// no such structure.)
//
// The result is plugged into the shared engine of `sobol.rs` through the
// `Sequence` trait. Everything else (clipping, exact-area quadtree, point
// location, output) is reused unchanged.
//
// The only difference with `sample_sobol()` is the sequence: GRTS stratifies
// the aligned 2^k x 2^k squares only, whereas Sobol (a (0,2)-sequence in base
// 2) stratifies all elementary intervals of equal area.

use crate::rng;
use crate::sobol::{check_seed, sample_from_wkb, IndexPlan, Sequence, UnitRegion};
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

/// Index plan: at most this many residues are kept (a few MB).
const PLAN_MAX_RESIDUES: usize = 1 << 18;
/// Index plan: deepest level, so that 4^level <= 2^52 and the unit-square
/// cell test stays exact.
const PLAN_MAX_LEVEL: u32 = 26;
/// Index plan: stop refining when a level keeps more than this share of the
/// previous level's fraction (diminishing returns) ...
const PLAN_STOP_RATIO: f64 = 0.9;
/// ... but only once the frontier holds at least this many cells. A small
/// region that straddles a corner of a coarse cell lights up all four
/// children and so shows no gain at that level, although the next level
/// prunes strongly; refining a frontier this small is nearly free.
const PLAN_MIN_FRONTIER: usize = 64;
/// ... and not before this level when nothing has been pruned yet.
const PLAN_MIN_UNPRUNED_LEVEL: u32 = 4;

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

/// Index of the permutation drawn at the node with hash `h`.
/// Multiply-shift: uniform on 0..24 up to a bias below 24 / 2^32.
#[inline]
fn perm_index(h: u64) -> usize {
    (((h >> 32) * 24) >> 32) as usize
}

/// Gather the even-position bits of `x` (bit 2j -> bit j): half of a Morton
/// de-interleave. Odd bits are dropped.
#[inline]
fn compact_even_bits(mut x: u64) -> u32 {
    x &= 0x5555_5555_5555_5555;
    x = (x | (x >> 1)) & 0x3333_3333_3333_3333;
    x = (x | (x >> 2)) & 0x0f0f_0f0f_0f0f_0f0f;
    x = (x | (x >> 4)) & 0x00ff_00ff_00ff_00ff;
    x = (x | (x >> 8)) & 0x0000_ffff_0000_ffff;
    x = (x | (x >> 16)) & 0x0000_0000_ffff_ffff;
    x as u32
}

/// Hash of the child node reached through original digit `d`.
#[inline]
fn child_hash(h: u64, d: u64) -> u64 {
    rng::mix(h.wrapping_add(GOLDEN.wrapping_mul(d + 1)))
}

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
            code = (code << 2) | PERMS[perm_index(h)][d as usize] as u64;
            // Descend: the child node is identified by (parent, original digit).
            h = child_hash(h, d);
        }
        code
    }
}

impl Sequence for GrtsSeq {
    /// Ranks and scan counts must stay exactly representable as R doubles.
    const INDEX_LIMIT: u64 = 1 << 53;
    /// Evaluated candidates (after the index plan), at the ~5e6 per second
    /// measured on a 1.3e8-index scan: about 3 minutes.
    const MAX_EXPECTED_SCAN: f64 = 1.0e9;

    fn index_plan(&self, region: &UnitRegion) -> IndexPlan {
        struct Node {
            h: u64,
            residue: u64,
            cx: u64,
            cy: u64,
        }
        let mut frontier = vec![Node {
            h: self.root,
            residue: 0,
            cx: 0,
            cy: 0,
        }];
        let mut best = IndexPlan::all();
        let mut prev_fraction = 1.0;

        for level in 0..PLAN_MAX_LEVEL {
            let child_level = level + 1;
            let mut next: Vec<Node> = Vec::with_capacity(frontier.len());
            let mut overflow = false;
            for node in &frontier {
                let perm = &PERMS[perm_index(node.h)];
                for d in 0..4u64 {
                    // Original digit d is visited as quadrant `s` of the cell;
                    // s = x_bit + 2 * y_bit, as in `xy`.
                    let s = perm[d as usize] as u64;
                    let (cx, cy) = (node.cx * 2 + (s & 1), node.cy * 2 + (s >> 1));
                    if region.intersects_cell(cx, cy, child_level) {
                        next.push(Node {
                            h: child_hash(node.h, d),
                            residue: node.residue | (d << (2 * level)),
                            cx,
                            cy,
                        });
                    }
                }
                if next.len() > PLAN_MAX_RESIDUES {
                    overflow = true;
                    break;
                }
            }
            if overflow || next.is_empty() {
                break;
            }

            let fraction = next.len() as f64 / 4f64.powi(child_level as i32);
            best = IndexPlan {
                log4_period: child_level,
                residues: next.iter().map(|n| n.residue).collect(),
                fraction,
            };
            if next.len() >= PLAN_MIN_FRONTIER
                && fraction >= PLAN_STOP_RATIO * prev_fraction
                && (fraction < 1.0 || child_level >= PLAN_MIN_UNPRUNED_LEVEL)
            {
                break;
            }
            prev_fraction = fraction;
            frontier = next;
        }
        // Nothing was pruned: visiting every index needs no residue list.
        if best.fraction == 1.0 {
            return IndexPlan::all();
        }
        best.residues.sort_unstable();
        best
    }

    #[inline]
    fn xy(&self, index: u64) -> (u32, u32) {
        // Digit d = x_bit + 2 * y_bit sits in bits (63 - 2l, 62 - 2l) of the
        // code, so x are the even and y the odd bits: a Morton de-interleave.
        let code = self.code(index);
        (compact_even_bits(code), compact_even_bits(code >> 1))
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

    // ---- index plan ------------------------------------------------------

    fn in_region(g: &GrtsSeq, i: u64, r: &UnitRegion) -> bool {
        let (x, y) = g.xy(i);
        let (u, v) = (x as f64 / 4_294_967_296.0, y as f64 / 4_294_967_296.0);
        u >= r.u_lo && u <= r.u_hi && v >= r.v_lo && v <= r.v_hi
    }

    fn region(u_lo: f64, u_hi: f64, v_lo: f64, v_hi: f64) -> UnitRegion {
        UnitRegion {
            u_lo,
            u_hi,
            v_lo,
            v_hi,
        }
    }

    // Golden values from the independent Python transcription.
    #[test]
    fn plans_are_pinned() {
        let p = GrtsSeq::new(42).index_plan(&region(0.2, 0.25, 0.6, 0.62));
        assert_eq!(p.log4_period, 10);
        assert_eq!(p.residues.len(), 1113);
        assert_eq!(p.residues[..5], [443, 699, 1467, 1723, 2747]);
        assert_eq!(p.residues[p.residues.len() - 2..], [1_046_203, 1_048_251]);

        let p = GrtsSeq::new(7).index_plan(&region(0.0, 0.001, 0.0, 0.001));
        assert_eq!(p.log4_period, 15);
        assert_eq!(p.residues.len(), 1089);
        assert_eq!(p.residues[..3], [164_919, 1_213_495, 2_262_071]);
        assert_eq!(
            p.residues[p.residues.len() - 2..],
            [1_071_809_591, 1_072_858_167]
        );

        // A region covering the whole square cannot prune anything: the plan
        // is the trivial "visit every index".
        let p = GrtsSeq::new(42).index_plan(&region(0.0, 1.0, 0.0, 1.0));
        assert_eq!(p.log4_period, 0);
        assert_eq!(p.residues, vec![0]);
        assert_eq!(p.fraction, 1.0);
    }

    /// A tiny region on the corner shared by four level-3 cells used to stop
    /// the refinement at level 3 (all four children lit up, so no apparent
    /// gain): fraction 6e-2 instead of 1e-14.
    #[test]
    fn plan_keeps_refining_for_a_small_region_on_a_coarse_corner() {
        let (c, w) = (0.375, 5e-8);
        let p = GrtsSeq::new(42).index_plan(&region(c - w, c + w, c - w, c + w));
        assert_eq!(p.log4_period, 26);
        assert_eq!(p.residues.len(), 64);
        assert!(p.fraction < 1e-13, "fraction {}", p.fraction);
        assert_eq!(
            p.residues[..4],
            [
                85_897_125_657_212,
                126_701_240_338_700,
                235_316_108_935_340,
                246_556_037_230_172
            ]
        );
        assert_eq!(
            p.residues[p.residues.len() - 2..],
            [4_457_440_759_595_180, 4_468_680_687_890_012]
        );
    }

    /// Reference implementation of the Morton de-interleave (bit by bit).
    fn xy_reference(code: u64) -> (u32, u32) {
        let (mut x, mut y) = (0u32, 0u32);
        for level in 0..LEVELS {
            let d = ((code >> (62 - 2 * level)) & 3) as u32;
            x |= (d & 1) << (31 - level);
            y |= (d >> 1) << (31 - level);
        }
        (x, y)
    }

    #[test]
    fn bit_compaction_matches_the_bitwise_deinterleave() {
        let g = GrtsSeq::new(11);
        for i in (0..5_000u64).chain([1 << 32, (1 << 40) + 5, u64::MAX]) {
            assert_eq!(g.xy(i), xy_reference(g.code(i)), "index {i}");
        }
        for c in [0u64, u64::MAX, 0x5555_5555_5555_5555, 0xaaaa_aaaa_aaaa_aaaa] {
            assert_eq!(
                (compact_even_bits(c), compact_even_bits(c >> 1)),
                xy_reference(c)
            );
        }
    }

    /// Soundness: no index whose point lies in the region is ever skipped.
    #[test]
    fn plan_never_skips_an_index_inside_the_region() {
        let regions = [
            region(0.2, 0.25, 0.6, 0.62),
            region(0.0, 1.0, 0.0, 0.01),  // thin strip
            region(0.99, 1.0, 0.99, 1.0), // corner
            region(0.4, 0.6, 0.4, 0.6),   // centre, straddles all quadrants
            region(0.3, 0.3, 0.7, 0.7),   // degenerate point
            region(0.0, 1.0, 0.0, 1.0),
        ];
        for seed in [0u64, 7, 42, 215_215] {
            let g = GrtsSeq::new(seed);
            for r in &regions {
                let plan = g.index_plan(r);
                let period = 1u64 << (2 * plan.log4_period);
                assert!(plan.residues.windows(2).all(|w| w[0] < w[1]));
                assert!(plan.residues.iter().all(|&x| x < period));
                for i in 0..50_000u64 {
                    if in_region(&g, i, r) {
                        assert!(
                            plan.residues.binary_search(&(i % period)).is_ok(),
                            "seed {seed}: index {i} skipped"
                        );
                    }
                }
            }
        }
    }

    /// The planned scan accepts exactly the indices of a scan of every index.
    #[test]
    fn planned_scan_equals_plain_scan() {
        for seed in [1u64, 42] {
            let g = GrtsSeq::new(seed);
            for r in [region(0.2, 0.25, 0.6, 0.62), region(0.0, 0.3, 0.0, 0.002)] {
                let want = 20usize;
                let plain: Vec<u64> = (0u64..)
                    .filter(|&i| in_region(&g, i, &r))
                    .take(want)
                    .collect();

                let plan = g.index_plan(&r);
                let period = 1u64 << (2 * plan.log4_period);
                let planned: Vec<u64> = (0u64..)
                    .flat_map(|pass| plan.residues.iter().map(move |&x| pass * period + x))
                    .filter(|&i| in_region(&g, i, &r))
                    .take(want)
                    .collect();
                assert_eq!(plain, planned, "seed {seed}");
            }
        }
    }

    #[test]
    fn small_regions_get_small_plans() {
        let g = GrtsSeq::new(3);
        let plan = g.index_plan(&region(0.5, 0.5 + 1e-7, 0.5, 0.5 + 1e-7));
        assert!(plan.residues.len() <= PLAN_MAX_RESIDUES);
        assert!(plan.fraction < 1e-6, "fraction {}", plan.fraction);
        assert!(plan.log4_period >= 10);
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
