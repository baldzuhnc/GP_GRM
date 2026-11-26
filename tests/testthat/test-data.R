test_that("gpgrm_data builds a consistent Stan data list", {
  prepared <- gpgrm_data(example_panel, time = "date")
  sd <- prepared$stan_data
  expect_s3_class(prepared, "gpgrm_data")
  expect_equal(sd$I, 60)
  expect_equal(sd$J, 4)
  expect_equal(sd$T, 8)
  expect_equal(sd$C, 5)
  expect_equal(sd$N, sum(!is.na(example_panel$response)))
  expect_equal(sd$time_points[1], 0)
  expect_true(all(diff(sd$time_points) > 0))
  expect_equal(prepared$n_dropped, sum(is.na(example_panel$response)))
})

test_that("gpgrm_data checks its input", {
  expect_error(gpgrm_data(example_panel), "Column\\(s\\) not found")
  bad <- example_panel
  bad$response[1] <- 0
  expect_error(gpgrm_data(bad, time = "date"), "coded 1")
  dup <- rbind(example_panel, example_panel[1, ])
  expect_error(gpgrm_data(dup, time = "date"), "more than once")
  expect_error(gpgrm_data(example_panel, time = "date", n_categories = 4), "go up to 5")
})

test_that("numeric time and n_categories are respected", {
  sim <- simulate_gp_grm(n_persons = 5, seed = 1)
  prepared <- gpgrm_data(sim$data, n_categories = 7)
  expect_equal(prepared$stan_data$C, 7)
  expect_null(prepared$time_origin)
})

test_that("Stan files are installed", {
  expect_true(file.exists(gpgrm_stan_file("gp_grm")))
  expect_true(file.exists(gpgrm_stan_file("gp_rsm")))
})
