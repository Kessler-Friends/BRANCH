test_that("the FDR level is required and strictly between zero and one", {
  tree <- data.frame(
    node = c("root", "leaf"),
    parent = c(NA, "root"),
    p_value = c(NA, 0.1)
  )

  expect_error(
    branch_hierarchical_test(tree, aggregation = "simes"),
    "strictly between 0 and 1"
  )
  for (bad in list(0, 1, -0.1, 1.1, NA_real_, Inf, c(0.1, 0.2), "0.1")) {
    expect_error(
      branch_hierarchical_test(tree, bad, aggregation = "simes"),
      "strictly between 0 and 1"
    )
  }
})

test_that("the aggregation method is required and validated", {
  tree <- data.frame(
    node = c("root", "leaf"),
    parent = c(NA, "root"),
    p_value = c(NA, 0.1)
  )

  expect_error(
    branch_hierarchical_test(tree, 0.05),
    "aggregation.*supplied explicitly"
  )
  expect_error(
    branch_hierarchical_test(tree, 0.05, aggregation = "other"),
    "aggregation"
  )
})

test_that("invalid trees and leaf p-values fail clearly", {
  expect_error(
    branch_hierarchical_test(
      data.frame(node = c("a", "b"), parent = c("b", "a"),
                 p_value = c(0.1, 0.2)),
      0.05, "simes"
    ),
    "exactly one root|acyclic"
  )
  expect_error(
    branch_hierarchical_test(
      data.frame(node = c("root", "leaf", "a", "b"),
                 parent = c(NA, "root", "b", "a"), p_value = c(NA, 0.1, NA, NA)),
      0.05, "simes"
    ),
    "acyclic"
  )
  expect_error(
    branch_hierarchical_test(
      data.frame(node = c("root", "a"), parent = c(NA, "root"),
                 p_value = c(NA, 2)),
      0.05, "simes"
    ),
    "invalid node.*a"
  )
  expect_error(
    branch_hierarchical_test(
      data.frame(node = c("a", "b"), parent = c("x", "y"),
                 p_value = c(0.1, 0.2)),
      0.05, "simes"
    ),
    "absent parent"
  )
})

test_that("numeric leaf p-values retain precision in both root conventions", {
  p <- 0.01 + 2e-17
  root <- data.frame(node = "root", parent = NA_character_, p_value = NA_real_)
  leaf <- data.frame(node = "leaf", parent = "root", p_value = p)

  for (input in list(rbind(root, leaf), leaf)) {
    fit <- branch_hierarchical_test(input, 0.01, "simes")
    expect_identical(fit$results$aggregated_p_value[2], p)
    expect_false(fit$results$rejected[2])

    input$p_value[input$node == "leaf"] <- 1 + .Machine$double.eps
    expect_error(branch_hierarchical_test(input, 0.01, "simes"),
                 "invalid node.*leaf")
  }
})

test_that("character and factor leaf p-values are parsed as numbers", {
  p <- c("0.01", "1e-6")
  for (values in list(p, factor(p))) {
    input <- data.frame(node = c("a", "b"), parent = "root", p_value = values)
    fit <- branch_hierarchical_test(input, 0.05, "simes")
    expect_identical(fit$results$aggregated_p_value[-1], c(0.01, 1e-6))
  }
})
