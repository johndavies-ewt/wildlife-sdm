test_that("pentad codes parse to the right square", {
  b <- pentad_bounds("2330_2915")
  expect_equal(b$xmin, 29.25)
  expect_equal(b$ymax, -23.5)
  expect_equal(b$ymax - b$ymin, 5 / 60)
  ctr <- pentad_centre("3405_1830")
  expect_equal(ctr$lat, -(34 + 5 / 60 + 2.5 / 60))
  expect_equal(ctr$lon, 18.5 + 2.5 / 60)
})

test_that("northern pentads extend north of the named corner", {
  b <- pentad_bounds("0010c3640")
  expect_equal(b$ymin, 10 / 60)
  expect_equal(b$xmin, 36 + 40 / 60)
})

test_that("monthly_long reshapes to one row per id and month", {
  w <- data.table::data.table(id = c("a", "b"))
  for (m in 1:12) w[[sprintf("tas_%02d", m)]] <- m
  l <- monthly_long(w, "id", "tas")
  expect_equal(nrow(l), 24)
  expect_equal(l[id == "a" & month == 7, tas_m], 7)
})

test_that("seasonal status is assigned from monthly values", {
  pred <- data.table::data.table(spp = 1, h3 = "x", month = 1:12,
                                 p_detect = c(.6, .6, .5, .1, 0, 0, 0, 0, .05, .3, .6, .6))
  s <- occurrence_status(pred)
  expect_equal(s$status, "summer visitor")
  expect_equal(s$best_months[[1]], c(1L, 2L, 3L, 11L, 12L))  # 0.5 >= 0.8 * 0.6
})
