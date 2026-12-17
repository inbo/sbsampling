# helper-sbsampling.R
# Shared helpers for the sbsampling tests. Everything that needs sf skips the
# calling test when sf is not installed, so tests need no skip lines of their
# own.

# ---- geometry builders ------------------------------------------------------

# Rings: exterior first, then holes.
poly_wkb <- function(...) {
  testthat::skip_if_not_installed("sf")
  poly <- sf::st_polygon(list(...))
  sf::st_as_binary(sf::st_sfc(poly, crs = 4326), EWKB = FALSE)[[1]]
}

multi_wkb <- function(...) {
  testthat::skip_if_not_installed("sf")
  sf::st_as_binary(sf::st_multipolygon(lapply(list(...), list)))
}

line_wkb <- function() {
  testthat::skip_if_not_installed("sf")
  sf::st_as_binary(sf::st_linestring(rbind(c(0, 0), c(1, 1))))
}

rect_ring <- function(xmin, ymin, xmax, ymax) {
  rbind(
    c(xmin, ymin), c(xmax, ymin), c(xmax, ymax), c(xmin, ymax), c(xmin, ymin)
  )
}

rect_wkb <- function(xmin, ymin, xmax, ymax) {
  poly_wkb(rect_ring(xmin, ymin, xmax, ymax))
}

# 1x1 degree square near the equator. The ring order (clockwise) is kept as in
# the original setup: the golden snapshots depend on the exact input bytes.
create_test_wkb <- function() {
  poly_wkb(matrix(c(0, 0, 0, 1, 1, 1, 1, 0, 0, 0), ncol = 2, byrow = TRUE))
}

create_tiny_wkb <- function() rect_wkb(0, 0, 0.05, 0.05)

# Unit square with a square hole in the middle (a quarter of the area).
holed_wkb <- function() {
  poly_wkb(rect_ring(0, 0, 1, 1), rect_ring(0.25, 0.25, 0.75, 0.75))
}

# ---- continuous samplers: the variant grid ----------------------------------

algorithms <- c("acceptance sampling", "warp", "routing")
sampler_fns <- list(
  sobol = sample_sobol, grts = sample_grts, srs = sample_srs
)
sampler_algs <- list(
  sobol = algorithms,
  grts = algorithms,
  srs = c("routing", "acceptance sampling")
)
cols3 <- c("lon", "lat", "rank")

# All (sampler, algorithm) pairs, optionally restricted. Each element has
# `sampler`, `algorithm`, `label` and `run(wkb, n, seed, ...)`.
cont_variants <- function(samplers = names(sampler_fns), algs = NULL) {
  grid <- do.call(rbind, lapply(samplers, function(s) {
    data.frame(sampler = s, algorithm = sampler_algs[[s]])
  }))
  if (!is.null(algs)) grid <- grid[grid$algorithm %in% algs, ]
  lapply(seq_len(nrow(grid)), function(i) {
    fn <- sampler_fns[[grid$sampler[i]]]
    alg <- grid$algorithm[i]
    list(
      sampler = grid$sampler[i],
      algorithm = alg,
      label = paste(grid$sampler[i], alg, sep = "/"),
      run = function(wkb, n, seed, ...) {
        fn(wkb, n = n, seed = seed, algorithm = alg, ...)
      }
    )
  })
}

# ---- expectations -----------------------------------------------------------

expect_same_points <- function(a, b, tolerance = 1e-7, info = NULL) {
  testthat::expect_equal(
    a[, cols3], b[, cols3],
    tolerance = tolerance, ignore_attr = TRUE, info = info
  )
}

# Planar containment (no CRS => GEOS, as the samplers treat lon/lat planar).
expect_points_in <- function(r, wkb, info = NULL) {
  testthat::skip_if_not_installed("sf")
  pts <- sf::st_as_sf(as.data.frame(r)[c("lon", "lat")],
                      coords = c("lon", "lat"))
  poly <- sf::st_as_sfc(structure(list(wkb), class = "WKB"))
  testthat::expect_true(
    all(sf::st_intersects(pts, poly, sparse = FALSE)),
    info = info
  )
}

# WGS-84 authalic coordinate s = sin(beta), as in sobol.rs (`lat_to_s`).
authalic_s <- function(lat) {
  s <- sin(lat * pi / 180)
  e2 <- 0.0066943799901413165
  (1 - e2) * (s / (1 - e2 * s^2) + atanh(sqrt(e2) * s) / sqrt(e2)) /
    1.9955310875028373
}

# Counts of points per cell of the 2^a x 2^b grid on the (lon, authalic
# latitude) rectangle `bbox` = c(xmin, ymin, xmax, ymax).
strata_counts <- function(r, a, b, bbox) {
  s <- authalic_s(bbox[c(2, 4)])
  u <- (r$lon - bbox[1]) / (bbox[3] - bbox[1])
  v <- (authalic_s(r$lat) - s[1]) / (s[2] - s[1])
  cell <- function(x, k) factor(pmin(floor(x * 2^k), 2^k - 1), 0:(2^k - 1))
  table(cell(u, a), cell(v, b))
}

# ---- hex --------------------------------------------------------------------

# The sample that contains every cell of the coverage.
hex_full <- function(wkb = create_test_wkb(), resolution = 4, seed = 42, ...) {
  n_all <- length(get_coverage_hex(wkb, resolution)) / 8
  sample_hex(wkb, n = n_all, resolution = resolution, seed = seed, ...)
}

# Hex string -> raw vector of little-endian u64 (the `cells` input format)
h3_hex_to_raw <- function(hex) {
  hex <- paste0(strrep("0", 16 - nchar(hex)), hex)
  bytes <- vapply(
    hex,
    \(h) strtoi(substring(h, seq(1, 15, by = 2), seq(2, 16, by = 2)), 16L),
    integer(8)
  )
  as.raw(as.vector(bytes[8:1, , drop = FALSE]))
}
