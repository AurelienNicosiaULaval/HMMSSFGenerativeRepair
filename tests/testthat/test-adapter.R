test_that("missing adapter elements produce informative errors", {
  expect_error(
    as_gmov_hmmssf(list(initial = c(1, 0)), adapter = "list"),
    "initial.*transition.*kernels|transition.*kernels"
  )
})

test_that("posterior sampler returns valid paths", {
  fit <- example_hmmssf_list(n = 15, seed = 31)
  states <- simulate_posterior_states(fit, n_sims = 4, seed = 32)
  expect_equal(dim(states), c(4L, 15L))
  expect_true(all(states >= 1 & states <= 2))
})

test_that("generic transition extraction remains explicit", {
  transition <- matrix(c(0.9, 0.1, 0.2, 0.8), nrow = 2, byrow = TRUE)
  expect_equal(
    extract_transition_probabilities(list(transition = transition)),
    transition
  )
})

test_that("hmmSSF transition data retain observed rows", {
  fit <- list(args = list(data = data.frame(
    obs = c(1, 0, 1),
    covariate = c(10, 20, 30)
  )))
  observed <- HMMSSFGenerativeRepair:::hmmssf_transition_data(fit)

  expect_equal(nrow(observed), 2L)
  expect_equal(observed$covariate, c(10, 30))
  expect_error(
    HMMSSFGenerativeRepair:::hmmssf_transition_data(list()),
    "unavailable"
  )
})
