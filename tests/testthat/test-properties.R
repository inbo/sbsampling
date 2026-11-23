test_that("the first 4 points visit the four equal-area quadrants", {
  skip_if_not_installed("sf")
  wkb <- rect_wkb(0, -1, 1, 1)
  for (alg in algorithms) {
    r <- sample_grts(wkb, n = 4, seed = 42, algorithm = alg)
    quad <- paste(r$lon >= 0.5, r$lat >= 0)
    expect_equal(length(unique(quad)), 4L, info = alg)
  }
})

test_that("any 4^k consecutive points stratify the longitude strips", {
  skip_if_not_installed("sf")
  wkb <- rect_wkb(0, -1, 1, 1)
  for (alg in algorithms) {
    r <- sample_grts(wkb, n = 64, seed = 5, algorithm = alg)
    for (start in c(1, 3, 10, 49)) {
      w <- r[start:(start + 15), ]
      expect_equal(
        as.vector(table(factor(floor(w$lon * 4), levels = 0:3))),
        rep(4L, 4), info = paste(alg, start)
      )
    }
  }
})

test_that("the three algorithms are quasi identical on rectangles", {
  skip_if_not_installed("sf")
  for (wkb in list(create_test_wkb(), rect_wkb(0.5, 0.5, 1.5, 1.5))) {
    ac <- sample_grts(wkb, n = 16, seed = 1, algorithm = "acceptance sampling")
    wa <- sample_grts(wkb, n = 16, seed = 1, algorithm = "warp")
    ro <- sample_grts(wkb, n = 16, seed = 1, algorithm = "routing")
    cols <- c("lon", "lat", "rank")
    expect_equal(wa[, cols], ac[, cols], tolerance = 1e-7, ignore_attr = TRUE)
    expect_equal(ro[, cols], ac[, cols], tolerance = 1e-7, ignore_attr = TRUE)
  }
})

test_that(
  "acceptance sampling and exact area, warp or routing are quasi identical for
  rectangular wkb inputs", {
    # Polygon 1: [0, 1] x [0, 1] from setup.R
    wkb1 <- create_test_wkb()
    poly2 <- sf::st_polygon(
      list(matrix(
        c(0.5, 0.5,
          0.5, 1.5,
          1.5, 1.5,
          1.5, 0.5,
          0.5, 0.5),
        ncol = 2, byrow = TRUE
      ))
    )
    wkb2 <- sf::st_as_binary(sf::st_sfc(poly2, crs = 4326), EWKB = FALSE)[[1]]

    ac1 <- sample_sobol(wkb1, n = 4, seed = 1, algorithm = "acceptance")
    ro1 <- sample_sobol(wkb1, n = 4, seed = 1, algorithm = "routing")
    wa1 <- sample_sobol(wkb1, n = 4, seed = 1, algorithm = "warp")
    expect_equal(
      ac1[, c("lon", "lat", "rank")],
      ro1[, c("lon", "lat", "rank")],
      tolerance = 1e-7
    )
    expect_equal(
      ac1[, c("lon", "lat", "rank")],
      wa1[, c("lon", "lat", "rank")],
      tolerance = 1e-7
    )
    ac2 <- sample_sobol(wkb2, n = 4, seed = 1, algorithm = "acceptance")
    ro2 <- sample_sobol(wkb2, n = 4, seed = 1, algorithm = "routing")
    wa2 <- sample_sobol(wkb2, n = 4, seed = 1, algorithm = "warp")
    expect_equal(
      ac2[, c("lon", "lat", "rank")],
      ro2[, c("lon", "lat", "rank")],
      tolerance = 1e-7
    )
    expect_equal(
      ac2[, c("lon", "lat", "rank")],
      wa2[, c("lon", "lat", "rank")],
      tolerance = 1e-7
    )
  }
)

test_that("prefix stability holds for every algorithm", {
  skip_if_not_installed("sf")
  wkb <- create_test_wkb()
  for (alg in algorithms) {
    small <- sample_grts(wkb, n = 10, seed = 7, algorithm = alg)
    large <- sample_grts(wkb, n = 25, seed = 7, algorithm = alg)
    expect_equal(
      small[, c("lon", "lat", "rank")],
      large[1:10, c("lon", "lat", "rank")],
      ignore_attr = TRUE
    )
  }
  for (alg in algorithms) {
    small <- sample_sobol(wkb, n = 10, seed = 7, algorithm = alg)
    large <- sample_sobol(wkb, n = 25, seed = 7, algorithm = alg)
    expect_equal(
      small[, c("lon", "lat", "rank")],
      large[1:10, c("lon", "lat", "rank")],
      ignore_attr = TRUE
    )
  }
})


test_that(
  "master_bbox maintains spatial sequence across overlapping polygons", {
    # 1. Setup geometries
    # Polygon 1: [0, 1] x [0, 1] from setup.R
    wkb1 <- create_test_wkb()

    # Polygon 2: [0.5, 1.5] x [0.5, 1.5] - heavily overlapping Polygon 1
    poly2 <- sf::st_polygon(
      list(matrix(
        c(0.5, 0.5,
          0.5, 1.5,
          1.5, 1.5,
          1.5, 0.5,
          0.5, 0.5),
        ncol = 2, byrow = TRUE
      ))
    )
    wkb2 <- sf::st_as_binary(sf::st_sfc(poly2, crs = 4326), EWKB = FALSE)[[1]]

    # 2. Define a master_bbox that covers both polygons
    mbbox <- c(0, 0, 1.5, 1.5)

    # 3. Sample both geometries with the same seed and master_bbox
    seed <- 42
    target_n <- 50

    res1 <- sample_sobol(wkb1, n = target_n, seed = seed, master_bbox = mbbox)
    res2 <- sample_sobol(wkb2, n = target_n, seed = seed, master_bbox = mbbox)
    res3 <- sample_grts(wkb1, n = target_n, seed = seed, master_bbox = mbbox)
    res4 <- sample_grts(wkb2, n = target_n, seed = seed, master_bbox = mbbox)

    # 4. Verify the sequence bounds were correctly registered in attributes
    expect_equal(unname(attr(res1, "sequence_bbox")), mbbox)
    expect_equal(unname(attr(res2, "sequence_bbox")), mbbox)
    expect_equal(unname(attr(res3, "sequence_bbox")), mbbox)
    expect_equal(unname(attr(res4, "sequence_bbox")), mbbox)

    # 5. Extract points that were sampled in both runs
    # Because the sequence is master-bbox-relative, points falling in the
    # intersection of wkb1 and wkb2 MUST share the exact same index.
    shared_indices_sobol <- intersect(res1$rank, res2$rank)
    shared_indices_grts <- intersect(res3$rank, res4$rank)

    # Assert that overlapping points exist (with n=50 and 25% area overlap,
    # we confidently expect multiple shared points).
    expect_true(length(shared_indices_sobol) > 0)
    expect_true(length(shared_indices_grts) > 0)

    # 6. Verify identical coordinates for shared indices
    # Subset both result sets to just the shared indices
    shared_res1 <- res1[res1$rank %in% shared_indices_sobol, ]
    shared_res2 <- res2[res2$rank %in% shared_indices_sobol, ]
    shared_res3 <- res3[res3$rank %in% shared_indices_grts, ]
    shared_res4 <- res4[res4$rank %in% shared_indices_grts, ]
    attributes(shared_res1) <- NULL
    attributes(shared_res2) <- NULL
    attributes(shared_res3) <- NULL
    attributes(shared_res4) <- NULL

    # The coordinates mapped from the streams must be identical
    expect_equal(shared_res1, shared_res2)
    expect_equal(shared_res3, shared_res4)

    # 7. Verification of independent (non-master) sampling behavior
    # If we sample WITHOUT master_bbox, the domains shift, and rank
    # collisions will yield completely different geographic coordinates.
    res_independent <- sample_sobol(
      wkb2, n = target_n, seed = seed, master_bbox = NULL
    )

    # Find an index shared between the master-bbox run and independent run
    control_indices <- intersect(res2$rank, res_independent$rank)
    expect_true(length(control_indices) > 0)

    idx <- control_indices[1]
    indep_point <- res_independent[res_independent$rank == idx, ]
    master_point <- res2[res2$rank == idx, ]

    # Assert they do NOT map to the same coordinates when domains differ
    expect_false(
      isTRUE(all.equal(indep_point$lon, master_point$lon)) &&
        isTRUE(all.equal(indep_point$lat, master_point$lat))
    )
  }
)

test_that("sort keys are pinned for the whole coverage", {
  skip_if_not_installed("sf")
  wkb <- create_test_wkb()
  n_all <- attr(sample_hex(wkb, n = 1, resolution = 4, seed = 1), "n_cells")
  r <- sample_hex(wkb, n = n_all, resolution = 4, seed = 215215)
  # Any change to the key pipeline changes this snapshot, i.e. every sample.
  expect_snapshot_value(setNames(r$sort_key, r$cell), style = "deparse")
})

# Hex string -> raw vector of little-endian u64 (the `cells` input format)
h3_hex_to_raw <- function(hex) {
  hex <- paste0(strrep("0", 16 - nchar(hex)), hex)
  bytes <- vapply(
    hex,
    function(h) {
      strtoi(substring(h, seq(1, 15, by = 2), seq(2, 16, by = 2)), 16L)
    },
    integer(8)
  )
  as.raw(as.vector(bytes[8:1, , drop = FALSE]))
}

test_that("res-15 sort keys are pinned across base cells and a pentagon", {
  # Expected keys come from an independent re-implementation of the key
  # (base-cell shuffle, per-parent permutations, bit layout), seed = 42.
  # Listed in ascending key order, which is the output order.
  expected <- c(
    "8f464b968480463" = "000206966a2dc89f", # Honolulu
    "8f7eb57221acba8" = "0003762b286a81b3", # near antimeridian
    "8ff2938565b506e" = "00052c403d32a73e", # near south pole
    "8f0326222a584e8" = "00085a58c61d4127", # near north pole
    "8f0800000000000" = "0008a4262a862d46", # pentagon (base cell 4)
    "8f66d33ab84b8db" = "0008f4d94631820c", # Quito
    "8f1fa4418c6905a" = "000a61af12d8a834", # Brussels
    "8fbe0e35cb15192" = "000d25a93602b308"  # Sydney
  )
  r <- sample_hex(
    cells = h3_hex_to_raw(names(expected)),
    n = length(expected),
    seed = 42
  )
  expect_equal(setNames(r$sort_key, r$cell), expected)
})

test_that("sort keys do not depend on the other cells or on input order", {
  skip_if_not_installed("sf")
  cov <- get_coverage_hex(create_test_wkb(), resolution = 5)
  m <- matrix(cov, nrow = 8)             # one H3 index (8 raw bytes) per column
  n_all <- ncol(m)
  full <- sample_hex(cells = cov, n = n_all, seed = 42)

  # same cells, reversed input order
  rev_cov <- as.vector(m[, rev(seq_len(n_all))])
  expect_equal(sample_hex(cells = rev_cov, n = n_all, seed = 42), full)

  # a subset of the cells: shared cells must carry identical keys
  idx <- seq(1, n_all, by = 3)
  sub <- sample_hex(cells = as.vector(m[, idx]), n = length(idx), seed = 42)
  expect_equal(sub$sort_key, full$sort_key[match(sub$cell, full$cell)])
})


