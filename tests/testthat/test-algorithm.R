test_that("Simes aggregation and inclusive BH boundary are correct", {
  tree <- data.frame(
    node = c("root", "a", "b"),
    parent = c(NA, "root", "root"),
    p_value = c(NA, 0.05, 0.5)
  )

  fit <- branch_hierarchical_test(
    tree,
    fdr_level = 0.1,
    aggregation = "simes"
  )

  expect_s3_class(fit, "branch_result")
  expect_identical(fit$results$node, tree$node)
  expect_identical(fit$results$parent, tree$parent)
  expect_equal(fit$results$aggregated_p_value, c(0.1, 0.05, 0.5))
  expect_identical(fit$results$rejected, c(TRUE, TRUE, FALSE))
  expect_equal(fit$results$bh_adjusted_p_value, c(NA, 0.1, 0.5))
  expect_equal(fit$results$rejection_threshold, c(NA, 0.1, 0.1))
  expect_equal(fit$results$selection_factor, c(1, 0.5, 0.5))
  expect_identical(fit$metadata$rejection_boundary, "<=")
  expect_identical(fit$metadata$fdr_level, 0.1)
  expect_false(fit$metadata$test_root)
})

test_that("Fisher aggregation is available as an explicit comparison", {
  tree <- data.frame(
    node = c("root", "a", "b"),
    parent = c(NA, "root", "root"),
    p_value = c(NA, 0.01, 0.04)
  )

  fit <- branch_hierarchical_test(tree, 0.05, aggregation = "fisher")

  expected <- stats::pchisq(
    -2 * sum(log(c(0.01, 0.04))), df = 4, lower.tail = FALSE
  )
  expect_equal(fit$results$aggregated_p_value[[1]], expected)
  expect_identical(fit$metadata$aggregation, "fisher")
})

test_that("Fisher aggregation preserves one child exactly at the cutoff", {
  tree <- data.frame(
    node = c("root", "interior", "leaf"),
    parent = c(NA, "root", "interior"),
    p_value = c(NA, NA, 0.05)
  )

  fit <- branch_hierarchical_test(tree, 0.05, aggregation = "fisher")

  expect_identical(fit$results$aggregated_p_value, rep(0.05, 3))
  expect_identical(fit$results$rejected, rep(TRUE, 3))
})

test_that("optional root testing gates its children without changing their cutoff", {
  tree <- data.frame(
    node = c("root", "a", "b"),
    parent = c(NA, "root", "root"),
    p_value = c(NA, 0.01, 1)
  )

  default <- branch_hierarchical_test(tree, 0.05, "fisher")
  expect_false(default$results$family_tested[[1]])
  expect_true(default$results$rejected[[2]])

  stopped_fit <- branch_hierarchical_test(
    tree, 0.05, "fisher", test_root = TRUE
  )
  expect_true(stopped_fit$metadata$test_root)
  stopped <- stopped_fit$results
  expect_identical(stopped$family_tested, c(TRUE, FALSE, FALSE))
  expect_identical(stopped$rejected, c(FALSE, NA, NA))
  expect_identical(stopped$rejection_threshold, c(0.05, NA, NA))

  passed <- branch_hierarchical_test(
    tree, 0.02, "simes", test_root = TRUE
  )$results
  expect_identical(passed$rejected, c(TRUE, TRUE, FALSE))
  expect_identical(passed$bh_adjusted_p_value[[1]], 0.02)
  expect_identical(passed$rejection_threshold, rep(0.02, 3))
})

test_that("testing recurses only through rejected internal nodes", {
  tree <- data.frame(
    node = c("root", "x", "y", "x1", "x2", "y1", "y2"),
    parent = c(NA, "root", "root", "x", "x", "y", "y"),
    p_value = c(NA, NA, NA, 0.001, 0.002, 0.8, 0.9)
  )

  fit <- branch_hierarchical_test(tree, 0.05, aggregation = "simes")
  result <- fit$results

  expect_true(result$rejected[result$node == "x"])
  expect_false(result$rejected[result$node == "y"])
  expect_true(all(result$family_tested[result$node %in% c("x1", "x2")]))
  expect_true(all(is.na(result$rejected[result$node %in% c("y1", "y2")])))
  expect_false(any(result$family_tested[result$node %in% c("y1", "y2")]))
})

test_that("one absent referenced parent is materialized as the root", {
  tree <- data.frame(
    node = c("a", "b"),
    parent = c("root", "root"),
    p_value = c(0.01, 0.2)
  )
  fit <- branch_hierarchical_test(tree, 0.05, aggregation = "simes")

  expect_identical(fit$results$node, c("root", "a", "b"))
  expect_true(fit$metadata$materialized_root)
  expect_identical(fit$metadata$root, "root")
})

test_that("a chain preserves user IDs that overlap with tree object fields", {
  tree <- data.frame(
    node = c("children", "root", "parent"),
    parent = c("parent", NA, "root"),
    p_value = c(0.01, NA, NA)
  )

  fit <- branch_hierarchical_test(tree, 0.05, "simes")

  expect_identical(fit$results$node, c("root", "parent", "children"))
  expect_identical(fit$results$parent, c(NA, "root", "parent"))
  expect_identical(fit$results$level, 1:3)
})

test_that("internal supplied p-values are ignored and metadata is complete", {
  tree <- data.frame(
    node = c("root", "a", "b"),
    parent = c(NA, "root", "root"),
    p_value = c(-1, 0.01, 0.2)
  )
  fit <- branch_hierarchical_test(tree, 0.01, aggregation = "simes")

  expect_equal(fit$results$aggregated_p_value[[1]], 0.02)
  expect_named(
    fit$metadata,
    c("fdr_level", "aggregation", "test_root", "rejection_boundary",
      "node_col", "parent_col", "p_col", "root", "n_nodes",
      "materialized_root", "package_version")
  )
})
