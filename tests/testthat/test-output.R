# test-output.R
# Shape, types, names, attributes, ordering and ranges of the returned
# objects. Cheap (n = 5), so every variant is checked.

# ---------------------------------------------------------------------------
# 1. Continuous samplers
# ---------------------------------------------------------------------------

test_that("continuous samplers return the documented structure", {
  wkb <- create_test_wkb()
  ref_attrs <- sort(names(attributes(sample_sobol(wkb, n = 5, seed = 42))))
  for (v in cont_variants()) {
    r <- v$run(wkb, n = 5, seed = 42)
    i <- v$label
    expect_s3_class(r, "data.frame")
    expect_named(r, cols3)
    expect_equal(nrow(r), 5L, info = i)
    expect_equal(nrow(v$run(wkb, n = 1, seed = 42)), 1L, info = i)
    expect_type(r$lon, "double")
    expect_type(r$lat, "double")
    expect_type(r$rank, "integer")
    expect_equal(sort(names(attributes(r))), ref_attrs, info = i)
    expect_type(attr(r, "seed"), "double")
    expect_equal(attr(r, "n"), 5L, info = i)
    expect_equal(attr(r, "algorithm"), v$algorithm, info = i)
    for (a in c("bbox", "sequence_bbox")) {
      expect_equal(names(attr(r, a)), c("xmin", "ymin", "xmax", "ymax"),
                   info = i)
    }
    expect_equal(r$rank, sort(r$rank), info = i)
    expect_false(anyDuplicated(r$rank) > 0, info = i)
    expect_true(all(r$lon >= 0 & r$lon <= 1 & r$lat >= 0 & r$lat <= 1),
                info = i)
  }
})

test_that("scan attributes: virtual scan for acceptance, zero rejection else", {
  wkb <- create_test_wkb()
  for (v in cont_variants()) {
    r <- v$run(wkb, n = 5, seed = 42)
    expect_type(attr(r, "indices_scanned"), "double")
    expect_type(attr(r, "acceptance_rate"), "double")
    if (v$algorithm == "acceptance sampling") {
      scanned <- max(r$rank) + 1
    } else {
      scanned <- 5
      expect_equal(r$rank, 0:4, info = v$label)
    }
    expect_equal(attr(r, "indices_scanned"), scanned, info = v$label)
    expect_equal(attr(r, "acceptance_rate"), 5 / scanned, info = v$label)
  }
})

# ---------------------------------------------------------------------------
# 2. Hex
# ---------------------------------------------------------------------------

test_that("sample_hex returns the documented structure", {
  r <- sample_hex(create_test_wkb(), n = 5, resolution = 4, seed = 42)
  expect_s3_class(r, "data.frame")
  expect_named(r, c("cell", "sort_key", "effective_key", "area_m2", "ip"))
  expect_type(r$cell, "character")
  expect_type(r$sort_key, "character")
  expect_type(r$area_m2, "double")
  expect_type(r$ip, "double")
  for (a in c("n_cells", "n", "resolution")) expect_type(attr(r, a), "integer")
  expect_type(attr(r, "sum_area_m2"), "double")
  expect_equal(attr(r, "containment"), "centroid")
  expect_false(attr(r, "area_correction"))
  expect_equal(attr(r, "n"), nrow(r))
  expect_gte(attr(r, "n_cells"), 5L)
  expect_gt(attr(r, "sum_area_m2"), 0)
  expect_true(all(r$area_m2 > 0))
  # lowercase hex, canonical H3 format (no leading zeros), 16-char sort keys
  expect_true(all(grepl("^[0-9a-f]+$", r$cell)))
  expect_false(any(grepl("^0[0-9a-f]", r$cell)))
  expect_true(all(grepl("^[0-9a-f]{16}$", r$sort_key)))
  expect_equal(r$sort_key, sort(r$sort_key))
  expect_false(anyDuplicated(r$cell) > 0)
  expect_false(anyDuplicated(r$sort_key) > 0)
})

test_that("sample_hex row counts: n = 1 and n = N", {
  wkb <- create_test_wkb()
  expect_equal(nrow(sample_hex(wkb, n = 1, resolution = 4, seed = 42)), 1L)
  full <- hex_full(wkb)
  expect_equal(nrow(full), attr(full, "n_cells"))
  expect_equal(full$sort_key, sort(full$sort_key))
})

test_that("area_correction = TRUE is flagged and ordered by effective key", {
  r <- sample_hex(
    create_test_wkb(), n = 5, resolution = 4, area_correction = TRUE, seed = 42
  )
  expect_true(attr(r, "area_correction"))
  expect_equal(r$effective_key, sort(r$effective_key))
})

test_that("get_coverage_hex returns raw bytes, 8 per cell", {
  cov <- get_coverage_hex(create_test_wkb(), resolution = 4)
  expect_type(cov, "raw")
  expect_equal(length(cov) %% 8, 0)
})

# ---------------------------------------------------------------------------
# 5. Energy measures
# ---------------------------------------------------------------------------

test_that("energy_balance() returns one finite non-negative number", {
  ref <- energy_reference_points(c(0, 10, 20, 30), c(0, 10, -10, 5))
  e <- energy_balance(data.frame(lon = 5, lat = 5), ref)
  expect_length(e, 1)
  expect_true(is.finite(e) && e >= 0)
  expect_output(print(ref), "sb_reference.*4 points.*equal weights")
})
