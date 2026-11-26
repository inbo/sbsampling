#' Simple Random Sample (SRS) of a polygon (i.i.d. uniform by area)
#'
#' @description
#' Draws `n` independent points uniformly with respect to area from a
#' `POLYGON` or `MULTIPOLYGON`.
#' It is the continuous-domain analogue of simple random sampling and is meant
#' as the unbalanced benchmark for [sample_sobol()] and [sample_grts()].
#'
#' The points live on the same equal-area plane `(lon, sin(authalic lat))`, are
#' clipped with the same exact areas and are produced by the same engine as
#' the Sobol and GRTS samplers.
#' Only the point sequence differs, so a difference in estimator variance
#' between the designs is attributable to the sequence, not to the area measure
#' or the sampling scheme.
#'
#' Because the domain is continuous, ties have probability zero and sampling
#' with or without replacement is the same design.
#'
#' @inheritParams sample_sobol
#' @param algorithm Character string:
#'   \itemize{
#'     \item \code{"routing"} (default): one uniform number per point is mapped
#'      through the cumulative clipped area of an exact-area quadtree. Zero
#'      rejection and exactly `n` points; robust for sparse and narrow domains.
#'      Points are located to within the leaf of a depth-28 quadtree (about
#'      1e-6 degrees for a global `master_bbox`, finer for smaller domains).
#'     \item \code{"acceptance sampling"}: candidates are drawn in the bounding
#'      box and kept when inside the polygon. With a `master_bbox` the result is
#'      a master sample: polygons that overlap share points in their
#'      intersection, with identical `rank` and coordinates.
#'   }
#'
#' @section Prefix stability:
#' Each element of the stream depends only on `seed` and its index, never on
#' `n`.
#' Calling with a larger `n2 > n1` and the same `seed` and polygon returns
#' a sample whose first `n1` rows equal the `n1` row result.
#' Unlike the balanced designs, the prefixes are valid i.i.d. samples but are
#' not spatially balanced.
#' For `"routing"` the prefix property is per polygon: the same stream value
#' lands in different places for different polygons.
#' With `"acceptance sampling"` and a common `master_bbox` it holds across
#' polygons.
#'
#' @section Using it as a benchmark:
#' The estimator of a domain mean is the sample mean with variance
#' `sigma^2 / n`, where `sigma^2` is the area-variance of the response over the
#' domain.
#' There is no finite population correction.
#' Compare variance ratios against the balanced designs evaluated on the same
#' continuous domain.
#' For discretised designs such as [sample_hex()], the matching benchmark is a
#' simple random sample of the same finite set of cells instead.
#'
#' @section Random number stream:
#' The stream is a counter-based `SplitMix64` generator keyed by `seed` with
#' domain separation from the Sobol and GRTS streams, so replicate `k` of the
#' balanced samplers and of this one are independent.
#'
#' @return A `data.frame` with `n` rows and columns `lon`, `lat` and `rank`
#'   (index into the random stream), with the same attributes as
#'   [sample_sobol()] and [sample_grts()].
#' @export
sample_srs <- function(
  wkb,
  n,
  seed,
  master_bbox = NULL,
  algorithm = c("routing", "acceptance sampling")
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

  res_df <- sample_srs_from_wkb(
    wkb_bytes = wkb,
    n = as.integer(n),
    seed = as.numeric(seed),
    master_bbox = master_bbox,
    algorithm = algorithm
  )

  finish_continuous(res_df, master_bbox)
}
