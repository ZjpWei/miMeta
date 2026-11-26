# miMeta 2.1.0

## SMESH update, November 2026

Version 2.1.0 was first posted in October 2026. In November 2026 the SMESH solver was revised
under the same version number, so a copy installed before the revision can give different results:
the clustering and the selected signatures of a fit can change, and so can the number of clusters
selected with `G = NULL`. A fit from the current copy records `"v6"` in
`diagnostics$solver$version`; a fit from the earlier copy has no `diagnostics$solver`. The Melody
method is unchanged; its one fix, for reproducibility, is listed under Melody below. The changes
to SMESH are:

* **Selection of the number of clusters.** The GIC now carries a parsimony margin for the number
  of clusters, `GIC(G) = (loss + complexity penalty) / 0.99^(G - 1)`. With `G = NULL`, a model
  with one more cluster is kept only if it lowers the unadjusted criterion by more than 1%. For a
  given `G` the margin is a constant factor, so it changes neither the clustering nor the effects
  of that fit. Every GIC the functions report (`gic`, `diagnostics$gic_path`,
  `diagnostics$candidates`, `diagnostics$starts`) is on this scale.

* **Comparison of clusterings.** The GIC reached at the end of an EM run is no longer what decides
  between clusterings: the same clustering can end its run at a much worse GIC than a fit of that
  clustering reaches. Stage 1 now collects every distinct clustering that converged starts reached
  at any support size the golden-section search visited, refits each with its assignment held
  fixed at every support size of the range, and reports the clustering and support size with the
  smallest GIC.

* **Exact fits for a fixed clustering.** Fits made with the cluster assignment held fixed are now
  solved exactly instead of by `abess`. Each context supplies one standard error per feature, so
  the weighted least-squares loss is a sum over features: the best set of coefficients is found
  feature by feature, and a dynamic program allocates the support size across features. This
  covers the refits at the end of Stage 1, the golden-section steps, and Stage 2 for up to four
  clusters; with more clusters Stage 2 uses one `abess` path over all support sizes. The earlier
  copy called `abess` once per support size and often missed the best subset.

* The `abess` search inside the EM iterations uses a larger swap size (`c.max = 10`) over all
  variables.

* `NMAX` now defaults to 30 instead of 20 in `smesh()` and `smesh.summary()`. The Melody defaults
  are unchanged.

* New entries in `diagnostics`: `s_range` and `s_selected` (support sizes compared and selected in
  Stage 1), `n_clusterings` and `candidates` (every clustering compared, best first, with its GIC,
  support size and cluster labels), `starts` (the GIC and clustering of every random start at
  every support size visited), `s_range_stage2` and `s_selected_stage2`, and `solver` (the fixed
  settings of the solver, including its version and the 1% margin).

* In `diagnostics`, `restart_gic` and `restart_convergence` now refer to the last support size in
  the search at which a start reached the reported clustering, and `selected_restart` to a start
  that reached it. The reported `gic` comes from the final fit of that clustering, so it can differ
  from `restart_gic[selected_restart]`.

## Melody, November 2026

* The help pages of `melody.null.model()`, `melody.get.summary()` and `melody.meta.summary()` now
  document every argument, with the descriptions of `melody()`. This change is to the
  documentation only.

* `melody.meta.summary()` and `melody()` now give identical results when run again after the same
  `set.seed()`. `abess()` reseeds R's random number generator from the clock when it returns, so
  the random step lengths in the search for the reference shifts did not follow the user's seed,
  and repeated runs differed slightly (coefficients by up to about 1e-3 on the `CRC_data`
  example). The generator's state is now restored after each `abess()` call, which also means
  that calling Melody no longer reseeds the session's random number stream. The method and its
  defaults are unchanged, but a seeded run gives a different result from one made with an earlier
  copy.

## New features

* Added **SMESH**, a structure-learning meta-analysis that groups contexts (for example, diseases
  or tumor types) into latent clusters with similar association profiles, and identifies microbial
  signatures that are shared by all clusters or specific to a subset of clusters. Unlike a
  fixed-effect meta-analysis, which summarizes each feature through one overall association, SMESH
  separates all-cluster-shared signatures from context-dependent ones.

* `smesh()` runs the whole procedure from sequencing read counts: it generates per-study
  association estimates and standard errors with PALM, combines the studies of each context by
  fixed-effect meta-analysis into one context-level summary, and fits the SMESH model. The `context` argument maps studies to contexts;
  `context = NULL` treats every study as its own context.

* `smesh.summary()` fits the mixture directly on context-level summary statistics, for summaries
  you already have or alternative summary statistics. By default the number of clusters `G` is
  selected by the minimum generalized information criterion (GIC) over the candidate values, and
  `support.ic` sets the information criterion for the sparse association model at each candidate
  `G`. The clustering is fitted from `nstart = 20` random starts by default.

* Both return, per covariate of interest, `effects` (the final cluster-level effect estimates from
  the unpenalized post-selection refit), `context_assignments`, `posterior_membership`,
  `mixing_proportions`, `gic`, and `diagnostics`. The diagnostics hold the GIC reached by each
  random start (`restart_gic`), whether it converged (`restart_convergence`), the start retained
  for the reported fit (`selected_restart`) and, when `G` is selected, the GIC of every candidate
  `G` (`gic_path`).

* With more than two clusters, the second stage builds a dense design over all `2^G - 1` cluster
  subsets. `smesh.summary()` estimates its working memory first and stops before allocation when
  the estimate exceeds 8 GB; the limit is set with `options(miMeta.max.stage2.gb = )`.

* `signature_table()` lists the selected signatures with their sharing category, active
  clusters, final effect and estimability in each cluster; `plot_signatures()` draws them as a
  heat map. A signature is all-cluster shared when it is selected in every cluster in which it is
  estimable, with at least two such clusters.

* Added the `sim_data` example data: 10 simulated contexts in two latent clusters, with 100
  features and 30 true signatures, used in the examples of the SMESH functions.

* Added a SMESH tutorial vignette, run on `sim_data` so that it builds in a few minutes.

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
