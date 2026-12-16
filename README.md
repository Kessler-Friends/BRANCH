# BRANCH

BRANCH (Brain-wide Regional Analysis with Control for Hierarchy) is an R
package for hierarchical multiple testing on rooted trees, including trees
whose leaves are at different depths. It combines p-values from the leaves
upward and applies the TreeBH procedure of
[Bogomolov et al. (2021)](https://doi.org/10.1093/biomet/asaa086) from the root
downward. The method is described in Ishii et al. (2026), *Whole-brain c-Fos map
reveals spatially interdigitated and molecularly distinct opioid and withdrawal
neuronal ensembles*, *Neuron*.

## Install

Install BRANCH directly from GitHub in R:

```r
install.packages("remotes")  # Once, if needed
remotes::install_github("Kessler-Friends/BRANCH")
```

The installer also installs `data.tree` from CRAN if needed.

## Run BRANCH on your own hierarchy

Supply a data frame with one row per node.
Each node should have a unique ID and specify its parent ID.
The root node's parent should be set to `NA`.
Leaf nodes must have p-values in `[0, 1]`, whereas p-values for interior nodes can be `NA`.
Any p-values supplied for interior nodes are ignored because BRANCH computes
them recursively from their children.
By default, BRANCH marks the root as rejected without testing it and starts
testing with its children. Set `test_root = TRUE` to test the root at
`fdr_level` and continue only if it is rejected.
See the example below (which uses the following tree) for a demonstration of the expected data structure and usage.

```text
root
|-- shallow  (p = 0.003)
|-- group_a
|   |-- a1   (p = 0.001)
|   `-- a2   (p = 0.2)
`-- group_b
    `-- b1   (p = 0.5)
```

```r
library(BRANCH)

tree <- data.frame(
  node = c("root", "shallow", "group_a", "a1", "a2", "group_b", "b1"),
  parent = c(NA, "root", "root", "group_a", "group_a", "root", "group_b"),
  p_value = c(NA, 0.003, NA, 0.001, 0.2, NA, 0.5)
)

fit <- branch_hierarchical_test(
  data = tree,
  fdr_level = 0.01,
  aggregation = "simes"
)

fit$results
```

Here are the testing columns from `fit$results` for this example. The cutoffs
for `a1` and `a2` are rounded for display.

| Node | Aggregated p-value | BH-adjusted p-value | Cutoff | Family tested | Rejected |
|---|---:|---:|---:|---|---|
| `root` | 0.0045 | `NA` | `NA` | `FALSE` | `TRUE` |
| `shallow` | 0.003 | 0.0045 | 0.01 | `TRUE` | `TRUE` |
| `group_a` | 0.002 | 0.0045 | 0.01 | `TRUE` | `TRUE` |
| `a1` | 0.001 | 0.002 | 0.006667 | `TRUE` | `TRUE` |
| `a2` | 0.2 | 0.2 | 0.006667 | `TRUE` | `FALSE` |
| `group_b` | 0.5 | 0.5 | 0.01 | `TRUE` | `FALSE` |
| `b1` | 0.5 | `NA` | `NA` | `FALSE` | `NA` |

An `NA` rejection status means the node was never tested. Here, `b1` was
never tested because `group_b` was not rejected. `fit$metadata` records
the FDR level, aggregation method, and `test_root` setting.

## Credits

BRANCH is described in
Ishii et al. (2026), *Whole-brain c-Fos map
reveals spatially interdigitated and molecularly distinct opioid and withdrawal
neuronal ensembles*, *Neuron*. The testing procedure is based on the approach
described in
[Bogomolov, Peterson, Benjamini, and Sabatti (2021)](https://doi.org/10.1093/biomet/asaa086).
The initial implementation was written by Daniel Kessler, adapted by Kentaro Ishii,
and this package was developed with assistance from OpenAI's Codex.
