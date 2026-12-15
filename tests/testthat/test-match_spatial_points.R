A_pts <- data.frame(
  id = c("fish1", "fish2", "fish3"),
  lat = c(40.7128, 40.7228, 40.7328),
  lon = c(-74.0060, -74.0160, -74.0260)
)
B_pts <- data.frame(
  id = c("grid1", "grid2"),
  lat = c(40.7000, 40.7500),
  lon = c(-74.0000, -74.0200)
)

test_that("geodesic matching finds the nearest point; fast matching approximates it", {
  skip_if_not_installed("geosphere")
  skip_if_not_installed("RANN")
  fast <- match_spatial_points(A_pts, B_pts, fast = TRUE)
  slow <- match_spatial_points(A_pts, B_pts, fast = FALSE)
  expect_equal(nrow(fast), nrow(A_pts))
  expect_named(fast, c("id_A_pts", "lat_A_pts", "lon_A_pts",
                       "id_B_pts", "lat_B_pts", "lon_B_pts", "distance_m"))
  # Fast matching uses Euclidean distance in degrees, so it can pick a different
  # neighbor than the geodesic search, but never a closer one
  expect_true(all(slow$distance_m <= fast$distance_m + 1e-6))
  expect_true(all(fast$distance_m > 0))

  # Geodesic distances to all candidates confirm the slow match is the nearest
  d_all <- sapply(seq_len(nrow(B_pts)), function(j) {
    geosphere::distGeo(A_pts[, c("lon", "lat")], B_pts[j, c("lon", "lat")])
  })
  expect_equal(slow$distance_m, apply(d_all, 1, min))

  # Well-separated points: both methods agree
  B_far <- data.frame(id = c("north", "south"), lat = c(41, 40), lon = c(-74, -74))
  A_far <- data.frame(id = c("a", "b"), lat = c(40.9, 40.1), lon = c(-74, -74))
  expect_equal(match_spatial_points(A_far, B_far)$id_B_far,
               match_spatial_points(A_far, B_far, fast = FALSE)$id_B_far)
})

test_that("max_dist removes distant matches", {
  skip_if_not_installed("geosphere")
  skip_if_not_installed("RANN")
  all_matches <- match_spatial_points(A_pts, B_pts)
  limit <- stats::median(all_matches$distance_m)
  limited <- match_spatial_points(A_pts, B_pts, max_dist = limit)
  far <- all_matches$distance_m > limit
  expect_true(all(is.na(limited$id_B_pts[far])))
  expect_true(all(is.na(limited$distance_m[far])))
  expect_equal(limited$id_B_pts[!far], all_matches$id_B_pts[!far])
})

test_that("empty inputs return an empty data frame with the expected columns", {
  skip_if_not_installed("geosphere")
  skip_if_not_installed("RANN")
  out <- match_spatial_points(A_pts[0, ], B_pts)
  expect_equal(nrow(out), 0L)
  expect_equal(ncol(out), 7L)
})

test_that("invalid coordinates are rejected", {
  skip_if_not_installed("geosphere")
  skip_if_not_installed("RANN")
  bad <- A_pts
  bad$lat[1] <- 100
  expect_error(match_spatial_points(bad, B_pts))
})
