#' Hierarchical multiple testing on a rooted tree
#'
#' BRANCH combines p-values from the leaves upward and applies TreeBH to test
#' families of hypotheses from the top down. It supports rooted trees whose
#' leaves are at different depths.
#'
#' @param data A data frame with one row per node. The default columns are
#'   `node` (node ID), `parent` (parent ID), and `p_value` (p-value).
#'   Use `node_col`, `parent_col`, and `p_col` to specify different column
#'   names. The parent IDs must define a single rooted tree.
#' @param fdr_level Target level for the hierarchical tests. Supply a single
#'   finite number strictly between 0 and 1.
#' @param aggregation Method for combining p-values. Supply `"simes"` or
#'   `"fisher"`. The BRANCH workflow in Ishii et al. uses `"simes"`.
#' @param node_col Name of the node ID column. Defaults to `"node"`. Use a
#'   unique, non-empty ID for every node.
#' @param parent_col Name of the parent ID column. Defaults to `"parent"`.
#'   Set the root node's parent to `NA`. If every row has a parent ID and
#'   exactly one of those IDs has no row of its own, BRANCH adds it as the root.
#' @param p_col Name of the p-value column. Defaults to `"p_value"`. Leaf
#'   p-values must be finite and in `[0, 1]`. P-values for interior nodes can
#'   be `NA`. Any values supplied for interior nodes are ignored because
#'   BRANCH computes them from their children.
#' @param test_root By default (`FALSE`), BRANCH marks the root as rejected
#'   without testing it and starts with its children. Set to `TRUE` to test
#'   the root at `fdr_level` and continue only if it is rejected.
#'
#' @return A `branch_result` list with two elements.
#'
#'   - `results` is a data frame with one row per node in pre-order, so each
#'     parent appears before its descendants. It gives the node and parent
#'     IDs, tree level, leaf indicator, and aggregated p-value. For leaves,
#'     the aggregated p-value is the supplied p-value.
#'     `family_tested` indicates whether a test was performed for that row.
#'     `bh_adjusted_p_value` is compared with `rejection_threshold` to obtain
#'     `rejected`. An `NA` rejection status means the node was never tested.
#'     With the default root behavior, the root has `family_tested = FALSE`
#'     and `rejected = TRUE`. `selection_factor` and `family_threshold` give
#'     the multiplier and cutoff for testing that node's children if the
#'     procedure reaches them.
#'   - `metadata` records `fdr_level`, `aggregation`, and `test_root`, along
#'     with the input column names, tree summary, and package version.
#'
#' @details For each rejected interior node, BRANCH applies the
#'   Benjamini-Hochberg adjustment to its children's p-values using
#'   [stats::p.adjust()]. It rejects children whose adjusted p-values are at
#'   or below the family cutoff. The cutoff is `fdr_level` multiplied by
#'   the product of rejection proportions in the families tested along the
#'   path above that family.
#'
#' @references
#' Bogomolov, Peterson, Benjamini, and Sabatti (2021). Hypotheses on a tree:
#' new error rates and testing strategies. *Biometrika*.
#' \doi{10.1093/biomet/asaa086}
#'
#' Ishii et al. (2026). Whole-brain c-Fos map reveals spatially interdigitated
#' and molecularly distinct opioid and withdrawal neuronal ensembles. *Neuron*.
#'
#' @examples
#' tree <- data.frame(
#'   node = c("root", "shallow", "group_a", "a1", "a2", "group_b", "b1"),
#'   parent = c(NA, "root", "root", "group_a", "group_a", "root", "group_b"),
#'   p_value = c(NA, 0.003, NA, 0.001, 0.2, NA, 0.5)
#' )
#' fit <- branch_hierarchical_test(
#'   data = tree,
#'   fdr_level = 0.01,
#'   aggregation = "simes"
#' )
#' fit$results
#'
#' @export
branch_hierarchical_test <- function(data, fdr_level, aggregation,
                                     node_col = "node",
                                     parent_col = "parent",
                                     p_col = "p_value",
                                     test_root = FALSE) {
  validate_fdr_level(fdr_level)
  validate_aggregation(aggregation)
  if (!is.logical(test_root) || length(test_root) != 1L || is.na(test_root)) {
    stop("`test_root` must be TRUE or FALSE.", call. = FALSE)
  }
  columns <- validate_columns(data, node_col, parent_col, p_col)

  tree <- build_tree(data, columns)
  aggregate_tree(tree$root, aggregation)
  test_tree(tree$root, fdr_level, test_root)

  node_field <- function(attribute) {
    unname(data.tree::Get(tree$nodes, attribute))
  }
  order <- node_field("input_row")
  bh_adjusted <- as.numeric(node_field("bh_adjusted_p_value"))
  results <- data.frame(
    node = tree$node[order],
    parent = tree$parent[order],
    level = as.integer(node_field("level")),
    is_leaf = node_field("isLeaf"),
    aggregated_p_value = node_field("aggregated_p_value"),
    rejected = node_field("rejected"),
    family_tested = !is.na(bh_adjusted),
    bh_adjusted_p_value = bh_adjusted,
    rejection_threshold = as.numeric(node_field("rejection_threshold")),
    selection_factor = node_field("selection_factor"),
    family_threshold = node_field("family_threshold"),
    stringsAsFactors = FALSE
  )

  metadata <- list(
    fdr_level = fdr_level,
    aggregation = aggregation,
    test_root = test_root,
    rejection_boundary = "<=",
    node_col = node_col,
    parent_col = parent_col,
    p_col = p_col,
    root = tree$node[tree$root$input_row],
    n_nodes = length(tree$node),
    materialized_root = tree$materialized_root,
    package_version = branch_version()
  )

  structure(list(results = results, metadata = metadata),
            class = "branch_result")
}

#' Print a BRANCH result
#'
#' @param x A `branch_result`.
#' @param ... Unused.
#'
#' @return `x`, invisibly.
#' @export
print.branch_result <- function(x, ...) {
  cat(
    "BRANCH hierarchical test\n",
    "  nodes: ", x$metadata$n_nodes, "\n",
    "  fdr_level: ", format(x$metadata$fdr_level), "\n",
    "  aggregation: ", x$metadata$aggregation, "\n",
    "  test_root: ", x$metadata$test_root, "\n",
    "  rejection boundary: ", x$metadata$rejection_boundary, "\n",
    "  rejected: ", sum(x$results$rejected %in% TRUE), "\n",
    sep = ""
  )
  invisible(x)
}

validate_fdr_level <- function(x) {
  if (missing(x) || !is.numeric(x) || length(x) != 1L ||
      is.na(x) || !is.finite(x) || x <= 0 || x >= 1) {
    stop("`fdr_level` must be a finite numeric scalar strictly between 0 and 1.",
         call. = FALSE)
  }
  invisible(x)
}

validate_aggregation <- function(x) {
  if (missing(x) || !is.character(x) || length(x) != 1L ||
      is.na(x) || !x %in% c("simes", "fisher")) {
    stop(
      '`aggregation` must be supplied explicitly and be one of: "simes", "fisher".',
      call. = FALSE
    )
  }
  invisible(x)
}

validate_columns <- function(data, node_col, parent_col, p_col) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  columns <- c(node_col, parent_col, p_col)
  if (any(lengths(list(node_col, parent_col, p_col)) != 1L) ||
      any(!vapply(columns, is.character, logical(1))) ||
      anyNA(columns) || any(columns == "")) {
    stop("Column arguments must each be one non-empty string.", call. = FALSE)
  }
  if (anyDuplicated(columns)) {
    stop("`node_col`, `parent_col`, and `p_col` must be distinct.",
         call. = FALSE)
  }
  missing_columns <- setdiff(columns, names(data))
  if (length(missing_columns)) {
    stop(sprintf("Missing required column(s): %s.",
                 paste(missing_columns, collapse = ", ")),
         call. = FALSE)
  }
  columns
}

normalize_identifier <- function(x) {
  x <- as.character(x)
  x[is.na(x) | trimws(x) == ""] <- NA_character_
  x
}

build_tree <- function(data, columns) {
  node <- normalize_identifier(data[[columns[[1L]]]])
  parent <- normalize_identifier(data[[columns[[2L]]]])

  if (!length(node)) {
    stop("`data` must contain at least one node.", call. = FALSE)
  }
  if (anyNA(node)) {
    stop("Node identifiers must be non-missing and non-empty.", call. = FALSE)
  }
  if (anyDuplicated(node)) {
    stop("Node identifiers must be unique.", call. = FALSE)
  }

  missing_parents <- setdiff(unique(stats::na.omit(parent)), node)
  materialized_root <- FALSE
  p_raw <- data[[columns[[3L]]]]
  p_value <- if (is.numeric(p_raw) && !is.complex(p_raw)) {
    as.numeric(p_raw)
  } else {
    suppressWarnings(as.numeric(as.character(p_raw)))
  }
  if (length(missing_parents) == 1L && !anyNA(parent)) {
    node <- c(node, missing_parents)
    parent <- c(parent, NA_character_)
    p_value <- c(p_value, NA_real_)
    materialized_root <- TRUE
  } else if (length(missing_parents)) {
    stop("The parent relation must define one tree; found absent parent(s): ",
         paste(missing_parents, collapse = ", "), ".", call. = FALSE)
  }

  root_row <- which(is.na(parent))
  if (length(root_row) != 1L) {
    stop("The parent relation must contain exactly one root.", call. = FALSE)
  }
  if (any(!is.na(parent) & parent == node)) {
    stop("A node cannot be its own parent.", call. = FALSE)
  }

  # data.tree exposes children by name on the parent object. Use internal
  # names so input IDs like "parent" or "children" remain valid.
  keys <- paste0("node_", seq_along(node))
  edges <- which(!is.na(parent))
  if (length(edges)) {
    parent_row <- match(parent[edges], node)
    if (!root_row %in% parent_row) {
      stop("The parent relation must be acyclic.", call. = FALSE)
    }
    # Put parents first to disambiguate networks with only one child per parent.
    root <- data.tree::FromDataFrameNetwork(data.frame(
      parent = keys[parent_row], child = keys[edges], input_row = edges
    ))
  } else {
    root <- data.tree::Node$new(keys[[root_row]])
  }
  root$input_row <- root_row
  nodes <- data.tree::Traverse(root)
  if (length(nodes) != length(node)) {
    stop("The parent relation must be acyclic.", call. = FALSE)
  }

  is_leaf <- !node %in% parent
  bad_leaf <- which(is_leaf & (is.na(p_value) | !is.finite(p_value) |
                                p_value < 0 | p_value > 1))
  if (length(bad_leaf)) {
    stop("Every leaf p-value must be finite and lie in [0, 1]; invalid node(s): ",
         paste(node[bad_leaf], collapse = ", "), ".", call. = FALSE)
  }

  data.tree::Do(nodes, function(current) {
    if (current$isLeaf) {
      current$aggregated_p_value <- p_value[[current$input_row]]
    }
  })

  list(
    root = root,
    nodes = nodes,
    node = node,
    parent = parent,
    materialized_root = materialized_root
  )
}

aggregate_tree <- function(tree, method) {
  combine <- switch(
    method,
    simes = function(p) {
      ordered <- sort(p)
      min(1, min(length(p) * ordered / seq_along(ordered)))
    },
    fisher = function(p) {
      if (length(p) == 1L) return(p[[1L]])
      if (any(p == 0)) return(0)
      stats::pchisq(-2 * sum(log(p)), df = 2 * length(p),
                    lower.tail = FALSE)
    }
  )

  tree$Do(function(node) {
    node$aggregated_p_value <- data.tree::Aggregate(
      node, attribute = "aggregated_p_value", aggFun = combine
    )
  }, traversal = "post-order", filterFun = data.tree::isNotLeaf)
}

test_tree <- function(tree, fdr_level, test_root) {
  tree$rejected <- TRUE
  if (test_root) {
    tree$bh_adjusted_p_value <- tree$aggregated_p_value
    tree$rejection_threshold <- fdr_level
    tree$rejected <- tree$bh_adjusted_p_value <= fdr_level
  }
  tree$selection_factor <- as.numeric(tree$rejected)
  tree$family_threshold <- tree$selection_factor * fdr_level

  test_family <- function(node) {
    children <- node$children
    threshold <- node$family_threshold
    child_p <- data.tree::Get(children, "aggregated_p_value")
    adjusted <- stats::p.adjust(child_p, method = "BH")
    rejected <- adjusted <= threshold
    selection_factor <- node$selection_factor * mean(rejected)

    for (i in seq_along(children)) {
      child <- children[[i]]
      child$bh_adjusted_p_value <- adjusted[[i]]
      child$rejection_threshold <- threshold
      child$rejected <- rejected[[i]]
      child$selection_factor <- selection_factor
      child$family_threshold <- selection_factor * fdr_level
      if (child$rejected && !child$isLeaf) test_family(child)
    }
  }
  if (tree$rejected && !tree$isLeaf) test_family(tree)
}

branch_version <- function() {
  tryCatch(
    as.character(utils::packageVersion("BRANCH")),
    error = function(...) "0.1.0"
  )
}
