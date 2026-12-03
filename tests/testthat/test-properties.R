# test-properties.R
# Properties the designs guarantee.
#
# Variant coverage: prefix stability, domain fidelity and rectangle
# equivalence run on every variant. Sequence-level properties run on
# acceptance sampling, where rank = index exposes the raw sequence; the
# rectangle equivalence then transfers them to warp and routing.

# ---------------------------------------------------------------------------
# 1. Continuous samplers: all variants
# ---------------------------------------------------------------------------

test_that("the first n1 rows of an n2 sample are the n1 sample", {
  wkb <- holed_wkb()
  for (v in cont_variants()) {
    expect_same_points(
      v$run(wkb, 10, 7), v$run(wkb, 25, 7)[1:10, ],
      info = v$label
    )
  }
})

test_that("points stay inside the polygon: holes and gaps stay empty", {
  holed <- holed_wkb()
  gap <- multi_wkb(rect_ring(0, 0, 1, 1), rect_ring(5, 0, 6, 1))
  for (v in cont_variants()) {
    r <- v$run(holed, 200, 3)
    expect_points_in(r, holed, v$label)
    expect_false(
      any(r$lon > 0.25 & r$lon < 0.75 & r$lat > 0.25 & r$lat < 0.75),
      info = v$label
    )
    expect_points_in(v$run(gap, 200, 3), gap, v$label)
  }
})

test_that("warp and routing reproduce acceptance sampling on rectangles", {
  rects <- list(
    create_test_wkb(), rect_wkb(0.5, 0.5, 1.5, 1.5), rect_wkb(0, -1, 1, 1)
  )
  for (nm in c("sobol", "grts")) { # srs routing consumes the pair differently
    f <- sampler_fns[[nm]]
    for (wkb in rects) {
      ref <- f(wkb, 64, 1, algorithm = "acceptance sampling")
      for (alg in c("warp", "routing")) {
        expect_same_points(f(wkb, 64, 1, algorithm = alg), ref,
                           info = paste(nm, alg))
      }
    }
  }
})

# ---------------------------------------------------------------------------
# 2. Continuous samplers: sequence properties
# ---------------------------------------------------------------------------
# The rectangle straddles the equator, so s = 0 <=> lat = 0 and no point is
# rejected: rank = index. # nolint: commented_code_linter

bb <- c(0, -1, 1, 1)
acc <- "acceptance sampling"

test_that("GRTS: any 4^k consecutive points hit each 2^k x 2^k cell once", {
  r <- sample_grts(rect_wkb(0, -1, 1, 1), n = 256, seed = 5, algorithm = acc)
  expect_equal(r$rank, 0:255)
  for (k in 1:3) {
    for (start in c(1, 3, 10, 49, 150)) { # aligned and sliding windows
      w <- r[start:(start + 4^k - 1), ]
      expect_true(all(strata_counts(w, k, k, bb) == 1),
                  info = paste("k =", k, "start =", start))
    }
  }
})

test_that("Sobol: the first 2^m points fill every elementary interval", {
  # (0, m, 2)-net: all 2^-a x 2^-b shapes with a + b = m, not only squares
  r <- sample_sobol(rect_wkb(0, -1, 1, 1), n = 64, seed = 5, algorithm = acc)
  expect_equal(r$rank, 0:63)
  for (m in 1:6) {
    for (a in 0:m) {
      expect_true(all(strata_counts(r[1:2^m, ], a, m - a, bb) == 1),
                  info = paste("m =", m, "a =", a))
    }
  }
})

test_that("SRS is uniform by area", {
  # Fixed seed => deterministic; tolerance is 5 binomial sd.
  n <- 4000
  for (v in cont_variants("srs")) {
    r <- v$run(holed_wkb(), n, 123)
    # left half: 0.375 of the 0.75 sampled area
    expect_true(abs(sum(r$lon < 0.5) - n / 2) < 5 * sqrt(n * 0.25),
                info = v$label)
    # lower-left quadrant minus the hole: 0.1875 of 0.75 = 1/4
    ll <- sum(r$lon < 0.5 & r$lat < 0.5)
    expect_true(abs(ll - n / 4) < 5 * sqrt(n * 0.25 * 0.75), info = v$label)
  }
})

test_that("routing allocates points to cells in proportion to clipped area", {
  # Holed square, so cell areas differ. For the first 4^k points of GRTS or
  # Sobol, u has exactly one value per stratum [j / 4^k, (j + 1) / 4^k).
  # Routing maps u through the cumulative clipped area, and every level-k
  # cell is a contiguous interval of that order. So a cell with area share p
  # holds n * p points up to +-2 (equal counts per cell would be wrong).
  # Work in the unit square (lon, authalic s), where the hole is a rectangle.
  hv <- (authalic_s(c(0.25, 0.75)) - authalic_s(0)) /
    (authalic_s(1) - authalic_s(0))
  overlap <- function(lo, hi, a, b) pmax(0, pmin(hi, b) - pmax(lo, a))
  for (nm in c("grts", "sobol")) {
    for (k in 2:3) {
      n <- 4^k
      r <- sampler_fns[[nm]](wkb = holed_wkb(), n = n, seed = 5,
                             algorithm = "routing")
      edges <- (0:2^k) / 2^k
      lo <- head(edges, -1)
      hi <- edges[-1]
      area <- 4^-k - outer(
        overlap(lo, hi, 0.25, 0.75), overlap(lo, hi, hv[1], hv[2])
      )
      counts <- strata_counts(r, k, k, c(0, 0, 1, 1))
      expect_true(
        all(abs(as.vector(counts) - n * as.vector(area) / sum(area)) <= 2),
        info = paste(nm, "k =", k)
      )
    }
  }
})

test_that("warp: the first split allocates points by the marginal area", {
  # Hole lon in [0.1, 0.5], lat in [0.25, 0.75]: it lies entirely in the left
  # half, so the left share of the area is p = (0.5 - 0.4 h) / (1 - 0.4 h)
  # with h the hole's height in the equal-area coordinate s.
  wkb <- poly_wkb(rect_ring(0, 0, 1, 1), rect_ring(0.1, 0.25, 0.5, 0.75))
  h <- (authalic_s(0.75) - authalic_s(0.25)) / (authalic_s(1) - authalic_s(0))
  p <- (0.5 - 0.4 * h) / (1 - 0.4 * h)
  n <- 64
  r <- sample_sobol(wkb = wkb, n = n, seed = 5, algorithm = "warp")
  # Sobol dim 0 is 1-D stratified (one point per 1/n), so |count - n p| <= 1
  expect_lte(abs(sum(r$lon < 0.5) - n * p), 1)
})

# ---------------------------------------------------------------------------
# 3. Continuous samplers: master sample (acceptance sampling only; routing and
#    warp depend on the exact area of each polygon by design)
# ---------------------------------------------------------------------------

test_that("with a master_bbox, overlapping polygons share points and ranks", {
  mb <- c(0, 0, 1.5, 1.5)
  w1 <- create_test_wkb()
  w2 <- rect_wkb(0.5, 0.5, 1.5, 1.5)
  for (v in cont_variants(algs = acc)) {
    r1 <- v$run(w1, 50, 42, master_bbox = mb)
    r2 <- v$run(w2, 50, 42, master_bbox = mb)
    expect_equal(unname(attr(r1, "sequence_bbox")), mb, info = v$label)
    shared <- intersect(r1$rank, r2$rank)
    expect_gt(length(shared), 0)
    expect_same_points(
      r1[r1$rank %in% shared, ], r2[r2$rank %in% shared, ],
      tolerance = 0, info = v$label
    )
    # control: without master_bbox the domain differs, so the same rank is a
    # different location
    indep <- v$run(w2, 50, 42)
    i <- intersect(r2$rank, indep$rank)[1]
    xy <- function(x) unlist(x[x$rank == i, c("lon", "lat")])
    expect_false(isTRUE(all.equal(xy(indep), xy(r2))), info = v$label)
  }
})

# ---------------------------------------------------------------------------
# 4. GRTS index plan (acceptance sampling only)
# ---------------------------------------------------------------------------

test_that("sparse GRTS acceptance equals a plain scan and is a master sample", {
  mb <- c(0, 0, 1.5, 1.5)
  sp <- c(0.3, 0.3, 0.4, 0.35)
  small <- sample_grts(
    do.call(rect_wkb, as.list(sp)), n = 10, seed = 7, master_bbox = mb,
    algorithm = acc
  )

  # Reference: the polygon equals the master bbox, so nothing is pruned and
  # every index 0, 1, 2, ... is evaluated and accepted (rank = index).
  n_big <- 20000
  big <- sample_grts(
    rect_wkb(0, 0, 1.5, 1.5), n = n_big, seed = 7, master_bbox = mb,
    algorithm = acc
  )
  expect_equal(big$rank, 0:(n_big - 1))
  inside <- big$lon >= sp[1] & big$lon <= sp[3] &
    big$lat >= sp[2] & big$lat <= sp[4]
  ref <- big[inside, ][1:10, ]
  expect_lt(max(small$rank), n_big) # the reference covers the sample
  expect_same_points(small, ref, tolerance = 0)
  # `indices_scanned` is the virtual scan length, as for a plain scan
  expect_equal(attr(small, "indices_scanned"), max(small$rank) + 1)

  # a second, overlapping sparse polygon shares ranks and coordinates
  b <- sample_grts(
    rect_wkb(0.35, 0.3, 0.45, 0.35), n = 10, seed = 7, master_bbox = mb,
    algorithm = acc
  )
  shared <- intersect(small$rank, b$rank)
  expect_gt(length(shared), 0)
  expect_same_points(
    small[small$rank %in% shared, ], b[b$rank %in% shared, ], tolerance = 0
  )
})

test_that("very sparse polygons are sampled by GRTS (sobol and srs refuse)", {
  side <- 1e-4 # fill ratio ~ 4e-9: a plain scan needs ~4e9 indices
  wkb <- rect_wkb(0.7, 0.7, 0.7 + side, 0.7 + side)
  res <- sample_grts(
    wkb, n = 20, seed = 7, master_bbox = c(0, 0, 1.5, 1.5), algorithm = acc
  )
  expect_equal(nrow(res), 20L)
  expect_points_in(res, wkb)
  expect_gt(attr(res, "indices_scanned"), 1e9)
  expect_equal(res$rank, sort(res$rank))
})

# ---------------------------------------------------------------------------
# 5. Hex
# ---------------------------------------------------------------------------

test_that("sort keys do not depend on the other cells or on input order", {
  cov <- get_coverage_hex(create_test_wkb(), resolution = 5)
  m <- matrix(cov, nrow = 8) # one H3 index (8 raw bytes) per column
  n_all <- ncol(m)
  full <- sample_hex(cells = cov, n = n_all, seed = 42)

  rev_cov <- as.vector(m[, rev(seq_len(n_all))])
  expect_equal(sample_hex(cells = rev_cov, n = n_all, seed = 42), full)

  idx <- seq(1, n_all, by = 3)
  sub <- sample_hex(cells = as.vector(m[, idx]), n = length(idx), seed = 42)
  expect_equal(sub$sort_key, full$sort_key[match(sub$cell, full$cell)])
})

test_that("WKB and cells pathways produce identical samples", {
  wkb <- create_test_wkb()
  out_wkb <- sample_hex(
    wkb, n = 10, resolution = 5, containment = "centroid", seed = 123
  )
  out_cells <- sample_hex(
    cells = get_coverage_hex(wkb, 5, "centroid"), n = 10, seed = 123
  )
  expect_equal(attr(out_cells, "containment"), "pre-computed")
  expect_equal(attr(out_cells, "n_duplicates_removed"), 0L)
  # expected metadata differences
  for (a in c("containment", "n_duplicates_removed")) {
    attr(out_wkb, a) <- NULL
    attr(out_cells, a) <- NULL
  }
  expect_equal(out_wkb, out_cells)
})

test_that("coverage grows with resolution and with a looser containment", {
  wkb <- create_test_wkb()
  expect_gt(
    length(get_coverage_hex(wkb, resolution = 4)),
    length(get_coverage_hex(wkb, resolution = 3))
  )
  expect_gte(
    length(get_coverage_hex(wkb, 4, "intersect")),
    length(get_coverage_hex(wkb, 4, "centroid"))
  )
})

test_that("n = N-1 excludes the cell with the highest sort key", {
  wkb <- create_test_wkb()
  full <- hex_full(wkb)
  less <- sample_hex(wkb, n = nrow(full) - 1, resolution = 4, seed = 42)
  expect_false(full$sort_key[nrow(full)] %in% less$sort_key)
})

test_that("area_correction changes the sample but not the sort keys", {
  wkb <- create_test_wkb()
  no <- sample_hex(wkb, n = 100, resolution = 6, seed = 42)
  yes <- sample_hex(wkb, n = 100, resolution = 6, area_correction = TRUE,
                    seed = 42)
  expect_false(identical(no$cell, yes$cell))
  shared <- intersect(no$cell, yes$cell)
  expect_gt(length(shared), 0)
  expect_equal(
    no$sort_key[match(shared, no$cell)],
    yes$sort_key[match(shared, yes$cell)]
  )
})

test_that("ip with area_correction = FALSE is n / N", {
  wkb <- create_test_wkb()
  r <- sample_hex(wkb, n = 5, resolution = 4, seed = 42)
  expect_equal(r$ip, rep(5 / attr(r, "n_cells"), 5))
  expect_true(all(r$ip > 0 & r$ip <= 1))
  expect_equal(sum(hex_full(wkb)$ip), attr(hex_full(wkb), "n_cells"))
})

test_that("ip with area_correction = TRUE is proportional to area", {
  wkb <- create_test_wkb()
  r <- sample_hex(wkb, n = 5, resolution = 4, area_correction = TRUE, seed = 42)
  expect_equal(r$ip, attr(r, "n") * r$area_m2 / attr(r, "sum_area_m2"),
               tolerance = 1e-12)
  expect_gt(length(unique(r$ip)), 1)
  expect_equal(rank(r$ip), rank(r$area_m2))
  expect_true(all(r$ip > 0 & r$ip <= 1))
  full <- hex_full(wkb, area_correction = TRUE)
  expect_equal(sum(full$ip), attr(full, "n_cells"), tolerance = 1e-10)
})

test_that("area sums are consistent and independent of area_correction", {
  full <- hex_full()
  expect_equal(sum(full$area_m2), attr(full, "sum_area_m2"), tolerance = 1e-9)
  full_ac <- hex_full(area_correction = TRUE)
  expect_equal(attr(full_ac, "sum_area_m2"), attr(full, "sum_area_m2"),
               tolerance = 1e-9)
  expect_equal(attr(full_ac, "n_cells"), attr(full, "n_cells"))
})

# ---------------------------------------------------------------------------
# 5. Energy measures
# ---------------------------------------------------------------------------

test_that("energy is zero when the sample is the reference", {
  lon <- c(0, 10, 20, 5)
  lat <- c(0, 40, -30, 80)
  ref <- energy_reference_points(lon, lat)
  expect_equal(energy_balance(data.frame(lon = lon, lat = lat), ref), 0,
               tolerance = 1e-9)
})

test_that("energy scales linearly with radius", {
  ref <- energy_reference_points(c(0, 10, 20), c(0, 10, 20))
  smp <- data.frame(lon = c(3, 4), lat = c(1, 2))
  expect_equal(energy_balance(smp, ref, radius = 2),
               2 * energy_balance(smp, ref, radius = 1))
})

test_that("weights equal duplicated reference points", {
  lon <- c(0, 10)
  lat <- c(0, 10)
  smp <- data.frame(lon = c(1, 3), lat = c(2, 4))
  w <- energy_reference_points(lon, lat, weights = c(3, 1))
  d <- energy_reference_points(c(0, 0, 0, 10), c(0, 0, 0, 10))
  expect_equal(energy_balance(smp, w), energy_balance(smp, d))
})

test_that("a balanced sample beats a clustered one on the same domain", {
  wkb <- sf::st_as_binary(sf::st_as_sfc("POLYGON((0 0,4 0,4 4,0 4,0 0))"))[[1]]
  ref <- energy_reference(wkb, m = 2^12)
  bal <- sample_sobol(wkb, 64, seed = 1, algorithm = "routing")
  clu <- data.frame(lon = runif(64, 0, 1), lat = runif(64, 0, 1))
  expect_lt(energy_balance(bal, ref), energy_balance(clu, ref))
})
