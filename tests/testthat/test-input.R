# test-input_edge_cases.R
# Errors and warnings. Checks that run before the algorithm dispatch are done
# once (default algorithm); R wrapper checks run once per sampler; checks tied
# to one branch (cost guards) say so.

# ---------------------------------------------------------------------------
# 1. Continuous samplers: wrapper checks, once per sampler
# ---------------------------------------------------------------------------

for (nm in names(sampler_fns)) {
  f <- sampler_fns[[nm]]

  test_that(paste(nm, "validates its arguments"), {
    wkb <- create_test_wkb()
    expect_error(f(wkb, n = -5, seed = 1), "`n` must be ")
    expect_error(f(wkb, n = 5, seed = -1), "`seed` must be ")
    expect_error(f("x", n = 5, seed = 1), "must be a raw byte vector")
    expect_error(
      f(wkb, n = 5, seed = 1, master_bbox = c(0, 0, 200, 1)),
      "`master_bbox` must be"
    )
    expect_error(f(wkb, n = 5, seed = 1, algorithm = "bogus"),
                 "should be one of")
  })

  test_that(paste(nm, "warns when master_bbox cuts the polygon, else not"), {
    wkb <- rect_wkb(0, 0, 2, 2)
    expect_warning(
      f(wkb, n = 10, seed = 1, master_bbox = c(0, 0, 1, 2)),
      "extends beyond"
    )
    expect_no_warning(f(wkb, n = 10, seed = 1, master_bbox = c(-1, -1, 3, 3)))
    expect_no_warning(f(wkb, n = 10, seed = 1, master_bbox = c(0, 0, 2, 2)))
  })
}

test_that("sample_srs has no warp algorithm", {
  expect_error(
    sample_srs(create_test_wkb(), n = 5, seed = 1, algorithm = "warp"),
    "should be one of"
  )
})

# ---------------------------------------------------------------------------
# 2. Continuous samplers: shared engine, before the dispatch (once)
# ---------------------------------------------------------------------------

test_that("non-polygon geometries give a clear error", {
  expect_error(
    sample_sobol(line_wkb(), n = 10, seed = 1),
    "Unsupported geometry type: LineString"
  )
})

test_that("a master_bbox that misses the geometry fails fast", {
  tri <- poly_wkb(rbind(c(0, 0), c(10, 0), c(0, 10), c(0, 0)))
  elapsed <- system.time(
    expect_error(
      sample_sobol(tri, n = 100, seed = 1, master_bbox = c(8, 8, 10, 10)),
      "zero computable area"
    )
  )[["elapsed"]]
  expect_lt(elapsed, 5)
})

# ---------------------------------------------------------------------------
# 3. Acceptance-only cost guard (grts is accelerated by its index plan and
#    succeeds on the same input, see test-properties.R)
# ---------------------------------------------------------------------------

test_that("acceptance sampling refuses hopeless scans (sobol, srs)", {
  wkb <- rect_wkb(0.7, 0.7, 0.7001, 0.7001) # fill ratio ~ 4e-9
  for (f in list(sample_sobol, sample_srs)) {
    expect_error(
      f(wkb, n = 20, seed = 7, master_bbox = c(0, 0, 1.5, 1.5),
        algorithm = "acceptance sampling"),
      "would need about"
    )
  }
})

# ---------------------------------------------------------------------------
# 4. Hex
# ---------------------------------------------------------------------------

test_that("sample_hex validates its arguments", {
  wkb <- create_test_wkb()
  expect_error(sample_hex(n = 5, seed = 42), "Either 'wkb' or 'cells' must be")
  expect_error(
    sample_hex(cells = "842a993ffffffff", n = 5, seed = 42),
    "must be a raw byte vector"
  )
  expect_error(sample_hex(wkb, n = -5, seed = 42), "`n` must be ")
  expect_error(sample_hex(wkb, n = 3, seed = -1), "`seed` must be ")
  for (res in c(-1, 16)) {
    expect_error(
      sample_hex(wkb, n = 3, resolution = res, seed = 42),
      "`resolution` must be"
    )
  }
  expect_error(
    sample_hex(wkb, n = 3, containment = "overlap", seed = 42),
    "should be one of"
  )
})

test_that("n beyond the coverage gives a clear error", {
  expect_error(
    sample_hex(create_test_wkb(), n = 50000, resolution = 2, seed = 42),
    "Target n"
  )
})

test_that("get_coverage_hex validates its arguments", {
  wkb <- create_test_wkb()
  for (bad in list("not raw", NULL)) {
    expect_error(
      get_coverage_hex(wkb = bad),
      "Input 'wkb' must be a raw byte vector"
    )
  }
  for (res in list(-1, 16, "5")) {
    expect_error(get_coverage_hex(wkb, resolution = res),
                 "`resolution` must be")
  }
  expect_error(get_coverage_hex(wkb, containment = "inside"),
               "should be one of")
  for (m in c("centroid", "intersect", "boundary", "covers")) {
    expect_no_error(get_coverage_hex(wkb, containment = m))
  }
})

# ---------------------------------------------------------------------------
# 5. Energy measures
# ---------------------------------------------------------------------------


test_that("energy_balance() rejects bad input", {
  ref <- energy_reference_points(c(0, 10, 20), c(0, 10, 20))
  smp <- data.frame(lon = c(1, 2), lat = c(1, 2))

  expect_error(energy_balance(smp, list()), "energy_reference")
  expect_error(energy_balance(smp[, "lon", drop = FALSE], ref), "lon.*lat")
  expect_error(energy_balance(smp, ref, radius = -1), "radius")

  bad <- ref
  bad$ref_term <- NA_real_
  expect_error(energy_balance(smp, bad), "malformed")
  bad <- ref
  bad$lat <- bad$lat[-1]
  expect_error(energy_balance(smp, bad), "malformed")

  # A corrupt ref_term must not be silently clamped to 0.
  bad <- ref
  bad$ref_term <- ref$ref_term + 1
  expect_error(energy_balance(smp, bad), "negative")

  expect_error(energy_balance(structure(smp, class = c("sf", "data.frame")),
                              ref), "sf")
  expect_error(energy_reference_points(1:3, 1:2), "length")
})
