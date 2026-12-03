# test-reproducibility.R
# Every pinned value of the package lives here (cross-platform golden values),
# plus seed behaviour. If a golden value changes, every sample changes.

# ---------------------------------------------------------------------------
# 1. Golden values
# ---------------------------------------------------------------------------
# style = "serialize" captures column types, float bit patterns and
# attributes. One named test per variant: reordering never shifts a key.

for (v in cont_variants()) {
  test_that(paste("snapshot:", v$label), {
    expect_snapshot_value(
      v$run(create_test_wkb(), n = 5, seed = 42),
      style = "serialize"
    )
  })
}

test_that("snapshot: hex sample", {
  expect_snapshot_value(
    sample_hex(
      create_test_wkb(), n = 5, resolution = 4, containment = "centroid",
      seed = 42
    ),
    style = "serialize"
  )
})

test_that("snapshot: coverage bytes", {
  expect_snapshot_value(
    get_coverage_hex(create_test_wkb(), resolution = 4,
                     containment = "centroid"),
    style = "serialize"
  )
})

test_that("snapshot: hex sort keys of a whole coverage", {
  r <- hex_full(seed = 215215)
  expect_snapshot_value(setNames(r$sort_key, r$cell), style = "deparse")
})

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

# ---------------------------------------------------------------------------
# 2. Seeds
# ---------------------------------------------------------------------------

test_that("same seed is identical, different seeds differ (continuous)", {
  wkb <- create_test_wkb()
  for (v in cont_variants()) {
    r1 <- v$run(wkb, 8, 42)
    expect_equal(r1, v$run(wkb, 8, 42), info = v$label)
    expect_false(identical(v$run(wkb, 8, 1)$lon, v$run(wkb, 8, 2)$lon),
                 info = v$label)
  }
})

test_that("same seed is identical, different seeds differ (hex)", {
  wkb <- create_test_wkb()
  hx <- function(seed, ac = FALSE, n = 5, res = 4) {
    sample_hex(wkb, n = n, resolution = res, area_correction = ac, seed = seed)
  }
  expect_equal(hx(42), hx(42))
  expect_equal(hx(7, TRUE, 100, 6), hx(7, TRUE, 100, 6))
  expect_false(identical(hx(1)$cell, hx(2)$cell))
  expect_false(identical(hx(7, TRUE)$cell, hx(8, TRUE)$cell))
})

test_that("sobol, grts and srs use independent streams for the same seed", {
  wkb <- create_test_wkb()
  lon <- lapply(sampler_fns, function(f) {
    f(wkb, n = 8, seed = 42, algorithm = "acceptance sampling")$lon
  })
  expect_length(unique(lon), length(sampler_fns))
})
