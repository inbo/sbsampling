#' Generate a GRTS-type Spatially Balanced Sample from a Polygon
#'
#' @description
#' Generates a spatially balanced sample from a `POLYGON` or `MULTIPOLYGON`
#' using the Generalized Random Tessellation Stratified (GRTS) construction in
#' continuous space.
#'
#' Element `i` of the sequence is a one-dimensional base-4 van der Corput
#' sequence, nested-uniformly (Owen) scrambled, whose scrambled digits are
#' Morton decoded into `(x, y)`: the low bit of each digit refines the
#' longitude, the high bit refines the equal-area latitude coordinate.
#' The reverse hierarchical ordering of GRTS is the radical inverse: the
#' least significant base-4 digit of `i` is the coarsest quadtree level.
#'
#' The function mirrors [sample_sobol()]: it uses the same equal-area
#' `(lon, sin(lat))` transform, the same exact-area quadtree engine, the same
#' algorithms and the same output.
#' Only the point sequence differs.
#'
#' @inheritParams sample_sobol
#' @param algorithm Character string specifying the sampling approach, see
#'   [sample_sobol()] for the details of each:
#'   \itemize{
#'     \item \code{"acceptance sampling"}: points of the sequence are
#'      generated in the bounding box and accepted when inside the polygon.
#'     \item \code{"warp"}: the two Morton-decoded coordinates are pushed down
#'      the exact-area quadtree separately (zero rejection).
#'     \item \code{"routing"}: the 1-D base-4 address of the element is routed
#'      down the exact-area quadtree. On a rectangle this is exactly the GRTS
#'      address tree, with the digit permutation of every node drawn by the
#'      scramble. Zero rejection.
#'   }
#'
#' @section Relation to GRTS and to `sample_sobol()`:
#' On a rectangle, the first `4^k` elements, and indeed any `4^k` consecutive
#' elements, contain exactly one point in each of the `2^k x 2^k` equal-area
#' cells.
#' This is the stratification guaranteed by GRTS.
#' It holds for the aligned squares only.
#' [sample_sobol()] uses a base-2 `(0, 2)`-sequence that additionally
#' stratifies every elementary interval of the same area (all `2^-a x 2^-b`
#' shapes, `a + b = 2k`), so its marginal and thin-rectangle balance is better.
#' The scramble used here permutes the four quadrants of every cell
#' independently, including swaps of the two axes, whereas the scramble of
#' [sample_sobol()] acts per axis.
#'
#' @section Sparse polygons:
#' For `"acceptance sampling"` the cost per accepted point is not the
#' `1 / fill` of a plain scan.
#' The cell of the sequence at quadtree level `k` is determined by the `k`
#' lowest base-4 digits of the index, so only a small, precomputed set of
#' residues modulo `4^k` can land inside the bounding box of a small polygon.
#' Only those indices are evaluated.
#' The accepted points and their `rank` are exactly those of a scan of every
#' index, so samples remain consistent across polygons sharing a `master_bbox`.
#' A 10 m x 10 m polygon in a master bounding box the size of Flanders needs a
#' few dozen evaluations instead of billions.
#' `indices_scanned` reports the length of the virtual scan (last `rank` + 1)
#' and `acceptance_rate` the corresponding `n / indices_scanned`.
#' [sample_sobol()] has no such structure and scans every index.
#'
#' @section Prefix stability:
#' Calling with the same `seed` and a larger `n` on the **same polygon**
#' returns a sample whose first rows equal the smaller sample.
#' Consecutive subsets of the sequence are spatially balanced.
#'
#ust @inheritSection sample_sobol Master bounding box
#' @inheritSection sample_sobol Area-equal sampling
#' @inheritSection sample_sobol Coordinate system
#'
#' @return A `data.frame` with the same columns and attributes as
#' [sample_sobol()]: `lon`, `lat` and `rank` (the index in the sequence), with
#' attributes `seed`, `n`, `algorithm`, `bbox`, `sequence_bbox`,
#' `indices_scanned` and `acceptance_rate`.
#' The `indices_scanned` attribute counts the sequence indices that were
#' evaluated, whatever the sequence.
#' Unlike [sample_sobol()], the index space is not limited to `2^32`: the
#' virtual scan may reach `2^53` indices (guarded by a limit on the number of
#' evaluated candidates, `1e9`).
#' `rank` is an integer, and becomes a double only when an accepted index
#' exceeds `2^31 - 1`.
#'
#' @references
#' Stevens, D. L., & Olsen, A. R. (2004). Spatially balanced sampling of
#' natural resources. \emph{Journal of the American Statistical Association},
#' 99(465), 262-278.
#'
#' Theobald, D. M., et al. (2007). Using GIS to generate spatially balanced
#' random survey designs for natural resource applications.
#' \emph{Environmental Management}, 40, 134-146.
#'
#' Owen, A. B. (1995). Randomly permuted (t,m,s)-nets and (t,s)-sequences.
#' In \emph{Monte Carlo and Quasi-Monte Carlo Methods in Scientific
#' Computing}, Lecture Notes in Statistics 106, 299-317.
#'
#' @seealso [sample_sobol()], [sample_hex()]
#' @export
sample_grts <- function(
  wkb,
  n,
  seed,
  master_bbox = NULL,
  algorithm = c("acceptance sampling", "warp", "routing")
) {
  algorithm <- match.arg(algorithm)

  stopifnot(
    "Input 'wkb' must be a raw byte vector representing WKB geometry." =
      is.raw(wkb),
    "`n` must be a whole number, > 0, not `NA`." = is_valid_n(n),
    "`seed` must be a whole number, >= 0, and < 2^53." = is_valid_seed(seed),
    "`master_bbox` must be length 4 numeric in decimal degrees" =
      is_valid_bbox(master_bbox)
  )

  res_df <- sample_grts_from_wkb(
    wkb_bytes = wkb,
    n = as.integer(n),
    seed = as.numeric(seed),
    master_bbox = master_bbox,
    algorithm = algorithm
  )

  finish_continuous(res_df, master_bbox)
}
