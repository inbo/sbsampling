# test-reproducibility.R
# Tests that sampler output is deterministic for a given seed, differs
# across seeds and seeds are cross-platform stable

# ---------------------------------------------------------------------------
# 1. Snapshot — cross-OS portability anchor
# ---------------------------------------------------------------------------

test_that("output is strictly portable across OS architectures", {
  skip_if_not_installed("sf")
  test_wkb <- create_test_wkb()
  sample_hex_out <- sample_hex(
    wkb         = test_wkb,
    n           = 5,
    resolution  = 4,
    containment = "centroid",
    seed        = 42
  )
  # style = "serialize" captures exact binary equivalence including column
  # types, float bit patterns, and attribute values.
  expect_snapshot_value(sample_hex_out, style = "serialize")

  for (alg in algorithms) {
    expect_snapshot_value(
      sample_sobol(test_wkb, n = 5, seed = 42, algorithm = alg),
      style = "serialize"
    )
  }

  for (alg in algorithms) {
    expect_snapshot_value(
      sample_grts(test_wkb, n = 5, seed = 42, algorithm = alg),
      style = "serialize"
    )
  }
})

# ---------------------------------------------------------------------------
# 2. Within session test
# ---------------------------------------------------------------------------

test_that("same seed produces identical results across calls", {
  skip_if_not_installed("sf")
  wkb <- create_test_wkb()
  r1 <- sample_hex(wkb, n = 5, resolution = 4, seed = 42)
  r2 <- sample_hex(wkb, n = 5, resolution = 4, seed = 42)
  expect_equal(r1, r2)

  r1 <- sample_hex(
    wkb, n = 100, resolution = 6, area_correction = TRUE, seed = 7
  )
  r2 <- sample_hex(
    wkb, n = 100, resolution = 6, area_correction = TRUE, seed = 7
  )
  expect_equal(r1, r2)

  for (alg in algorithms) {
    r1 <- sample_sobol(wkb, n = 8, seed = 42, algorithm = alg)
    r2 <- sample_sobol(wkb, n = 8, seed = 42, algorithm = alg)
    expect_equal(r1, r2)
  }
  for (alg in algorithms) {
    r1 <- sample_grts(wkb, n = 8, seed = 42, algorithm = alg)
    r2 <- sample_grts(wkb, n = 8, seed = 42, algorithm = alg)
    expect_equal(r1, r2)
  }
})

test_that("different seeds produce different selections", {
  skip_if_not_installed("sf")
  wkb <- create_test_wkb()
  r1 <- sample_hex(wkb, n = 5, resolution = 4, seed = 1)
  r2 <- sample_hex(wkb, n = 5, resolution = 4, seed = 2)
  expect_false(identical(r1$cell, r2$cell))

  r1 <- sample_hex(wkb, n = 5, resolution = 4, area_correction = TRUE, seed = 7)
  r2 <- sample_hex(wkb, n = 5, resolution = 4, area_correction = TRUE, seed = 8)
  expect_false(identical(r1$cell, r2$cell))

  for (alg in algorithms) {
    r1 <- sample_sobol(wkb, n = 8, seed = 1, algorithm = alg)
    r2 <- sample_sobol(wkb, n = 8, seed = 2, algorithm = alg)
    expect_false(identical(r1$lon, r2$lon))
  }
  for (alg in algorithms) {
    r1 <- sample_grts(wkb, n = 8, seed = 1, algorithm = alg)
    r2 <- sample_grts(wkb, n = 8, seed = 2, algorithm = alg)
    expect_false(identical(r1$lon, r2$lon))
  }
})

test_that("GRTS and Sobol give different samples for the same seed", {
  skip_if_not_installed("sf")
  wkb <- create_test_wkb()
  expect_false(identical(
    sample_grts(wkb, n = 8, seed = 42)$lon,
    sample_sobol(wkb, n = 8, seed = 42)$lon
  ))
})

