# miMeta 2.1.0

## New features

* Added **SMESH**, a structure-learning meta-analysis that groups contexts (for example, diseases
  or tumor types) into latent clusters with similar association profiles, and identifies microbial
  signatures that are shared by all clusters or specific to a subset of clusters. Unlike a
  fixed-effect meta-analysis, which summarizes each feature through one overall association, SMESH
  separates all-cluster-shared signatures from context-dependent ones.

* `smesh()` runs the whole procedure from sequencing read counts: it generates per-study
  association estimates and standard errors with PALM, combines the studies of each context by
  fixed-effect meta-analysis into one context-level summary, and fits the SMESH model. The
  `context` argument maps studies to contexts; `context = NULL` treats every study as its own
  context.

* `smesh.summary()` fits the mixture directly on context-level summary statistics, for summaries
  you already have or alternative summary statistics.

* **Number of clusters.** `G` is a single number, a vector of candidates (for example `G = 1:6`),
  or `NULL`, which uses the candidates 1 to `min(L - 1, round(2L/3))` for `L` contexts. With more
  than one candidate, every candidate is fitted and the one with the smallest generalized
  information criterion (GIC) is returned; `diagnostics$gic_path` lists the GIC of every
  candidate, so that `G` can also be chosen from the shape of the path. The GIC of a fit is the
  weighted least-squares loss plus the complexity penalty of `support.ic`, which counts the
  nonzero coefficients and the `G - 1` mixing proportions. `support.ic` is `"EBIC"` by default
  (the extended BIC of Chen and Chen, 2008); `"BIC"`, `"HBIC"` and `"KBIC"` are also available.

* **Fitting.** The clustering is fitted by an EM algorithm from `nstart = 20` random starts,
  seeded `1, ..., nstart`; each start assigns the contexts to the `G` clusters at random with every
  cluster holding at least one context. A start stops when, between iterations, the posterior
  membership probabilities and the scaled cluster-level coefficients change by at most `tol`
  (default `1e-3`) and no context changes its most probable cluster, or after `NMAX = 50`
  iterations. Stage 1 collects every distinct clustering with `G`
  nonempty clusters that converged starts reached at the support sizes visited by a
  golden-section search, refits each with its assignment held fixed at every support size of the
  range, and reports the clustering and support size with the smallest GIC. A candidate `G` at
  which no start reached a clustering with `G` nonempty clusters has an infinite GIC, with a
  warning. Stage 2 then holds the clustering fixed and selects, for each feature, the subset of
  clusters in which it is active among all `2^G - 1` nonempty subsets.

* **Exact fits for a fixed clustering.** Each context supplies one standard error per feature, so
  the weighted least-squares loss is a sum over features: with the cluster assignment held fixed,
  the best set of coefficients is found feature by feature, and a dynamic program allocates the
  support size across features. This covers the refits of Stage 1 and Stage 2 for up to four
  clusters; with more clusters Stage 2 uses one `abess` path over all support sizes.

* The session's random number stream is restored when `smesh()` or `smesh.summary()` returns.

* Both return, per covariate of interest, `effects` (the final cluster-level effect estimates from
  the unpenalized post-selection refit), `context_assignments`, `posterior_membership`,
  `mixing_proportions`, `gic`, and `diagnostics`. The diagnostics hold the GIC reached by each
  random start (`restart_gic`), whether it converged (`restart_convergence`) and a start that
  reached the reported clustering (`selected_restart`); the support sizes compared and selected
  in Stage 1 (`s_range`, `s_selected`) and Stage 2 (`s_range_stage2`, `s_selected_stage2`); the
  number of distinct clusterings compared (`n_clusterings`) and set aside because a cluster held
  no context (`n_clusterings_empty`); every clustering compared, best first (`candidates`); every
  random start at every support size visited (`starts`); and, with more than one candidate `G`,
  `gic_path`.

* With more than four clusters, Stage 2 builds a dense design over all `2^G - 1` cluster subsets.
  `smesh.summary()` estimates its working memory first and stops before allocation when the
  estimate exceeds 8 GB; the limit is set with `options(miMeta.max.stage2.gb = )`.

* `signature_table()` lists the selected signatures with their sharing category, active
  clusters, final effect and estimability in each cluster; `plot_signatures()` draws them as a
  heat map. A signature is all-cluster shared when it is selected in every cluster in which it is
  estimable, with at least two such clusters.

* Added the `sim_data` example data: 10 simulated contexts in two latent clusters, with 100
  features and 30 true signatures, used in the examples of the SMESH functions.

* Added a SMESH tutorial vignette, run on `sim_data` so that it builds in a few minutes.

## Melody

* The help pages of `melody.null.model()`, `melody.get.summary()` and `melody.meta.summary()`
  document every argument, with the descriptions of `melody()`.

* `melody.meta.summary()` and `melody()` give identical results when run again after the same
  `set.seed()`. The random number generator's state is restored after each `abess()` call, which
  reseeds it from the clock, so calling Melody no longer reseeds the session's random number
  stream. The method and its defaults are unchanged, but a seeded run gives a different result
  from one made with version 1.1.0.

* `melody.get.summary()` accepts `covariate.interest` as a matrix when `melody.null.model()` has
  removed samples (those with no more than `depth.filter` reads); it stopped with an error in that
  case.

## Breaking changes

* The count-matrix argument of `melody()` and `melody.null.model()` is renamed from `rel.abd` to
  `feature.counts`, and is used under that name by `smesh()` as well. It takes nonnegative
  sequencing read counts, which should not be converted to proportions or normalized. Code that
  passes `rel.abd =` must be updated.

## Dependencies

* `PALM` (>= 0.1.1) is now imported, for the per-study summary statistics `smesh()` generates.
  It is installed from <https://github.com/ZjpWei/PALM_package>;
  `devtools::install_github("ZjpWei/miMeta")` pulls it in automatically. PALM 0.1.1 names its
  count-matrix argument `feature.counts`, as miMeta does.

* Added `Matrix` to Imports.

# miMeta 1.1.0

* Melody: meta-analysis of microbiome association studies for discovering generalizable microbial
  signatures. `melody()`, `melody.null.model()`, `melody.get.summary()` and
  `melody.meta.summary()`.
