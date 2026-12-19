cfg_m <- list(masks = list(elev_buffer_m = 200, soft_factor = 0.1, min_habitat_fraction = 0.05))
pred <- data.table::data.table(spp = 1L, h3 = c("a", "b", "c", "d"), month = 1L, p_detect = 0.5)
cells <- data.table::data.table(h3 = c("a", "b", "c", "d"), elev = c(500, 1200, 1400, 1300),
                                iso2 = c("ZA", "ZA", "ZA", "BW"), hab_forest_afromontane = c(0, 0.3, 0.01, 0.4))
base_traits <- data.table::data.table(spp = 1L, mask_mode = "hard", elev_min_m = 1000, elev_max_m = 1600,
  countries_present = "ZA,LS,SZ", habitat_required = TRUE, habitat_primary = "forest_afromontane",
  habitat_secondary = NA_character_)

test_that("hard masks zero cells outside elevation, country and habitat", {
  out <- apply_masks(pred, base_traits, cells, cfg_m)[order(h3)]
  expect_equal(out$p_detect, c(0, 0.5, 0, 0))
  expect_equal(out$mask_reason, c("below elevation range", NA, "required habitat absent",
                                  "country not on checklist"))
  expect_equal(out$p_model, rep(0.5, 4))
})

test_that("soft masks down-weight and ignore habitat", {
  tr <- data.table::copy(base_traits)[, mask_mode := "soft"]
  out <- apply_masks(pred, tr, cells, cfg_m)[order(h3)]
  expect_equal(out$p_detect, c(0.05, 0.5, 0.5, 0.05))
})

test_that("mode none leaves predictions unchanged", {
  tr <- data.table::copy(base_traits)[, mask_mode := "none"]
  out <- apply_masks(pred, tr, cells, cfg_m)
  expect_equal(out$p_detect, pred$p_detect)
})
