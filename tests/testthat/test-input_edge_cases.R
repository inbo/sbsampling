test_that(
  "acceptance sampling fails fast when geometry misses the master bbox", {
    skip_if_not_installed("sf")
    tri <- sf::st_as_binary(sf::st_polygon(list(
      rbind(c(0, 0), c(10, 0), c(0, 10), c(0, 0))
    )))
    t <- system.time(
      expect_error(
        sample_sobol(tri, n = 100, seed = 1,
                     master_bbox = c(8, 8, 10, 10),
                     algorithm = "acceptance sampling"),
        "zero computable area"
      )
    )[["elapsed"]]
    expect_lt(t, 5)
  }
)

test_that("non-polygon geometries give a clear error", {
  skip_if_not_installed("sf")
  line <- sf::st_as_binary(sf::st_linestring(rbind(c(0, 0), c(1, 1))))
  for (alg in c("acceptance sampling", "routing", "warp")) {
    expect_error(
      sample_sobol(line, n = 10, seed = 1, algorithm = alg),
      "Unsupported geometry type: LineString"
    )
  }
})


test_that("sample_grts validates its input", {
  skip_if_not_installed("sf")
  wkb <- create_test_wkb()
  expect_error(sample_grts(wkb, n = -5, seed = 1), "`n` must be ")
  expect_error(sample_grts(wkb, n = 5, seed = -1), "`seed` must be ")
  expect_error(sample_grts("x", n = 5, seed = 1), "must be a raw byte vector")
  line <- sf::st_as_binary(sf::st_linestring(rbind(c(0, 0), c(1, 1))))
  for (alg in algorithms) {
    expect_error(
      sample_grts(line, n = 10, seed = 1, algorithm = alg),
      "Unsupported geometry type: LineString"
    )
  }
})

test_that("master_bbox warns as in sample_sobol", {
  skip_if_not_installed("sf")
  wkb <- rect_wkb(0, 0, 2, 2)
  expect_warning(
    sample_grts(wkb, n = 10, seed = 1, master_bbox = c(0, 0, 1, 2)),
    "extends beyond"
  )
  expect_no_warning(
    sample_grts(wkb, n = 10, seed = 1, master_bbox = c(-1, -1, 3, 3))
  )
})

test_that("master_bbox smaller than polygon bbox warns", {
  sq <- sf::st_polygon(list(rbind(c(0, 0), c(2, 0), c(2, 2), c(0, 2), c(0, 0))))
  wkb <- sf::st_as_binary(sq)
  expect_warning(
    sample_sobol(wkb, n = 10, seed = 1, master_bbox = c(0, 0, 1, 2)),
    "extends beyond"
  )
})

test_that("master_bbox covering polygon bbox does not warn", {
  sq <- sf::st_polygon(list(rbind(c(0, 0), c(2, 0), c(2, 2), c(0, 2), c(0, 0))))
  wkb <- sf::st_as_binary(sq)
  expect_no_warning(
    sample_sobol(wkb, n = 10, seed = 1, master_bbox = c(-1, -1, 3, 3))
  )
  expect_no_warning(
    sample_sobol(wkb, n = 10, seed = 1, master_bbox = c(0, 0, 2, 2))
  )
})

