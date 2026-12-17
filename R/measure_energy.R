#' Reference measure for the energy balance measure
#'
#' @description
#' Builds the reference against which [energy_balance()] compares a sample.
#' For a continuous domain the reference is a large, low-discrepancy,
#' area-uniform point set: a scrambled Sobol sample of the polygon, by default
#' pushed through the exact-area quadtree with `algorithm = "warp"`, which
#' keeps the two Sobol coordinates separate and so preserves the 2-D net
#' structure wherever the polygon fills a cell.
#' The `O(m^2)` reference-only term of the statistic is computed once and
#' stored, so evaluating many samples of the same domain costs `O(n * m)` each.
#'
#' @inheritParams sample_sobol
#' @param m Integer. Number of reference points. Powers of two keep the Sobol
#'   net intact. The reference error decreases roughly as `1 / m`, whereas the
#'   cost of the reference term grows as `m^2`.
#' @param seed Numeric. Seed of the reference sequence. Use a fixed value that
#'   is **never** used for the samples that are evaluated: a sample drawn with
#'   the same Sobol seed would share points with the reference and look
#'   artificially balanced.
#'
#' @param algorithm `"warp"` (default) or `"routing"`; see [sample_sobol()].
#'   Both are zero-rejection and prefix stable.
#'
#' @return An object of class `"sb_reference"`: a list with `lon`, `lat`,
#'   `weights` (`NULL`, i.e. equal) and `ref_term`.
#' @seealso [energy_balance()]
#' @export
energy_reference <- function(
  wkb,
  m = 2^14,
  seed = 2^40 + 1,
  master_bbox = NULL,
  algorithm = c("warp", "routing")
) {
  algorithm <- match.arg(algorithm)
  ref <- sample_sobol(
    wkb,
    n = m,
    seed = seed,
    master_bbox = master_bbox,
    algorithm = algorithm
  )
  as_sb_reference(ref$lon, ref$lat, weights = NULL)
}

#' @rdname energy_reference
#' @param lon,lat Numeric vectors. Points of a discrete population (for
#'   example H3 cell centroids), in decimal degrees.
#' @param weights Optional non-negative numeric vector, one value per point
#'   (for example cell areas). `NULL` means equal weights.
#' @export
energy_reference_points <- function(lon, lat, weights = NULL) {
  stopifnot(
    is.numeric(lon),
    is.numeric(lat),
    length(lon) == length(lat),
    is.null(weights) || length(weights) == length(lon)
  )
  as_sb_reference(as.numeric(lon), as.numeric(lat), weights)
}

as_sb_reference <- function(lon, lat, weights) {
  w <- if (is.null(weights)) NULL else as.numeric(weights)
  structure(
    list(
      lon = lon,
      lat = lat,
      weights = w,
      ref_term = energy_ref_term(lon, lat, w)
    ),
    class = "sb_reference"
  )
}

#' Energy statistic: a spatial balance measure
#'
#' @description
#' Energy distance between the empirical distribution of a sample and a
#' reference measure of the study area,
#' \deqn{E = 2\,\mathbb{E}\,d(X, Y) - \mathbb{E}\,d(X, X') -
#'  \mathbb{E}\,d(Y, Y'),}
#' with `X, X'` independent draws from the sample, `Y, Y'` independent draws
#' from the reference and `d` the straight-line (chord) distance between
#' points on the sphere.
#' `E >= 0`, and `E = 0` only if the sample reproduces the reference.
#' A spatially balanced sample spreads evenly over the domain and has a small
#' `E`; clustering (points closer to each other than the reference is) and
#' holes (parts of the domain far from every sample point) both increase `E`.
#'
#' @param sample A `data.frame` with columns `lon` and `lat` (for example the
#'   output of [sample_sobol()]), unsnapped.
#' @param reference An `"sb_reference"` from [energy_reference()] or
#'   [energy_reference_points()].
#' @param radius Sphere radius used to express the distances. Default: mean
#'   Earth radius in km, so that `E` is in km.
#'
#' @details
#' The statistic is the V-statistic form, which is never negative.
#' For a fixed domain the reference term is constant, so it does not change
#' the ranking of designs, but it makes values comparable across domains and
#' makes `E = 0` mean perfect agreement.
#' The error of the reference measure is of order `1 / m`; keep it well below
#' the values to compare, or compare with the same reference.
#' The reference term is `O(m^2)`; the sample terms cost `O(n * m)`.
#'
#' `E` also depends on the sample size: for an i.i.d. sample (see
#' [sample_srs()]) its expectation is `E d(Y, Y') / n`, where `E d(Y, Y')` is
#' the reference term, so every design's `E` shrinks as `n` grows.
#' Compare designs at equal `n`, or relative to the i.i.d. benchmark
#' `ref_term / n` (in the units of `radius`).
#'
#' The energy statistic has been proposed by Grafström and Prentius (2026) as a
#' suitable statistic to measure spatial balance of a sample.
#'
#' @references
#' Grafström A. & Prentius W. (2026).
#' Distributionally balanced sampling designs.
#' Biometrics 82 (3): ujag124. https://doi.org/10.1093/biomtc/ujag124.
#'
#' @return A single number.
#' @seealso [energy_reference()]
#' @export
energy_balance <- function(
  sample,
  reference,
  radius = 6371.0088
) {
  if (inherits(sample, c("sf", "sfc"))) {
    stop(
      "`sample` must be a data.frame with numeric columns `lon` and `lat`; ",
      "convert an sf object with `sf::st_coordinates()` first.",
      call. = FALSE
    )
  }
  stopifnot(
    "`reference`
    must come from energy_reference() or energy_reference_points()." =
      inherits(reference, "sb_reference"),
    "`reference` is malformed; rebuild it with energy_reference()." =
      is_valid_reference(reference),
    "`sample` must have numeric columns `lon` and `lat`." =
      is.numeric(sample[["lon"]]) && is.numeric(sample[["lat"]]),
    "`radius` must be a positive number." =
      is.numeric(radius) && length(radius) == 1 && radius > 0
  )
  e <- energy_stat(
    x_lon = as.numeric(sample$lon),
    x_lat = as.numeric(sample$lat),
    y_lon = reference$lon,
    y_lat = reference$lat,
    weights_ = reference$weights,
    ref_term = reference$ref_term
  )
  # Round-off can leave about -1e-16 * ref_term when the sample equals the
  # reference. Anything clearly below that means a corrupt reference.
  if (!is.finite(e) || e < -1e-9 * max(1, reference$ref_term)) {
    stop(
      "The energy statistic is not finite or is clearly negative; ",
      "the reference is probably corrupt. Rebuild it with energy_reference().",
      call. = FALSE
    )
  }
  max(e, 0) * radius
}

is_valid_weights <- function(w, m) {
  if (is.null(w)) {
    return(TRUE)
  }
  is.numeric(w) && length(w) == m && all(is.finite(w) & w >= 0)
}

is_valid_reference <- function(x) {
  m <- length(x$lon)
  valid_coords <- is.numeric(x$lon) && is.numeric(x$lat) &&
    m > 0 && length(x$lat) == m
  valid_ref <- is.numeric(x$ref_term) && length(x$ref_term) == 1 &&
    is.finite(x$ref_term)

  valid_coords && valid_ref && is_valid_weights(x$weights, m)
}

#' @export
print.sb_reference <- function(x, ...) {
  cat(
    "<sb_reference> ", length(x$lon), " points, ",
    if (is.null(x$weights)) "equal weights" else "custom weights",
    ", ref_term = ", format(x$ref_term, digits = 6), " (unit sphere)\n",
    sep = ""
  )
  invisible(x)
}
