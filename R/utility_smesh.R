# =============================================================================
#  Internal functions of SMESH.  None is exported; the user-facing functions are
#  smesh() and smesh.summary().
# =============================================================================
#  How a fit is computed
#    Stage 1, for one number of clusters G: random starts of an EM algorithm
#      whose sparse M step is solved by abess, at the support sizes visited by a
#      golden-section search.  Every distinct clustering with G nonempty
#      clusters that converged starts reached is then refitted with its
#      assignment held fixed, at every support size of the range, and the
#      clustering and support size with the smallest GIC are kept.
#    Stage 2: with the clustering fixed, the sharing patterns are
#      selected over all 2^G - 1 cluster subsets, at every support size up to
#      the one Stage 1 selected.
#    Fits with the assignment held fixed are solved exactly: with one standard
#      error per feature the weighted least-squares loss is a sum over features,
#      so the best set of atoms is found feature by feature and a dynamic
#      program allocates the support size across features.  Stage 2 with
#      G > EXACT_STAGE2_MAX_G uses abess over the whole support path instead.
#    GIC = weighted least-squares loss + complexity penalty, see gic_value().
# =============================================================================

## Swap size of the abess splicing search.
ABESS_CMAX <- 10

## Largest G for which Stage 2 is solved exactly.  The number of linearly
## independent sets of sharing patterns per feature grows quickly with G (1,490
## at G = 4, 137,177 at G = 5), so larger G use abess over the whole support path.
EXACT_STAGE2_MAX_G <- 4

## Share of the support range, on each side of the selected support size, whose
## GIC is kept per candidate clustering in diagnostics$candidates$gic_by_s.
GIC_PATH_WINDOW <- 0.1

get_lasso_pre <- function(summary.stat.study,
                          G,
                          D_mat,
                          feature.ID,
                          feature.set,
                          study.ID){

  L <- length(study.ID)
  if(L == 1){
    tmp.taxa.mat <- feature.set[[study.ID]]
    taxa.mat <- matrix(tmp.taxa.mat, nrow = 1)
    colnames(taxa.mat) <- names(tmp.taxa.mat)
  }else{
    taxa.mat <- NULL
    for(d in study.ID){
      tmp.taxa.mat <- feature.set[[d]]
      taxa.mat <- rbind(taxa.mat, tmp.taxa.mat)
    }
  }
  rownames(taxa.mat) <- study.ID
  nonempty.id <- names(which(colSums(taxa.mat) > 0))
  empty.id <- names(which(colSums(taxa.mat) == 0))
  mu.len <- length(nonempty.id)
  taxa.mat <- taxa.mat[,nonempty.id]
  if(L == 1){
    taxa.mat <- matrix(taxa.mat, nrow = 1)
    colnames(taxa.mat) <- nonempty.id
    rownames(taxa.mat) <- study.ID
  }
  N <- sum(sapply(summary.stat.study, function(d){d$n}))
  k.l <- apply(taxa.mat, 1, sum)

  if(G == 1){
    D_sparse <- Matrix::Matrix(1, sparse = TRUE)
  }else{
    D_sparse <- Matrix::Matrix(t(D_mat), sparse = TRUE)
  }

  Y_list <- list()
  R_mat <- matrix(0, nrow = L, ncol = length(feature.ID), dimnames = list(study.ID, feature.ID))
  for (d in study.ID) {
    loc.k <- which(d == study.ID)
    Sigma.chol <- Matrix::Diagonal(
      x = sqrt(1 / diag(summary.stat.study[[d]]$cov))
    )

    ## Record R matrix
    R_mat[d, names(summary.stat.study[[d]]$est)] <- 1

    ## New Y_l = 1_G %x% weighted beta_hat_l
    y_l <- Sigma.chol %*% summary.stat.study[[d]]$est
    Y_list[[loc.k]] <- as.vector(rep(y_l, times = G))
  }
  Y.enlarge <- unlist(Y_list)

  ## Number of coefficients in the enlarged design, ncol(D %x% A_l); it sets the
  ## upper end of the support-size search.
  n.coef <- ncol(D_sparse) * mu.len

  lasso.mat <- list(Y.enlarge = Y.enlarge,
                    n.coef = n.coef,
                    R_mat = R_mat,
                    taxa.mat = taxa.mat,
                    k.l = k.l,
                    N = N,
                    mu.len = mu.len,
                    nonempty.id = nonempty.id,
                    empty.id = empty.id,
                    feature.ID = feature.ID,
                    study.ID = study.ID)

  return(lasso.mat)
}

# =============================================================================
#  Sparse M step: abess
# =============================================================================

## GIC of a fit: weighted least-squares loss plus complexity penalty.
gic_value <- function(q_loss, ic){
  q_loss + ic
}

## Complexity penalty of the GIC for `df` nonzero coefficients out of `n.par`.
ic_value <- function(df, n.par, N, tune.type){
  if(tune.type == "BIC"){
    df * log(N) / N
  }else if(tune.type == "KBIC"){
    df * log(max(exp(1), log(n.par))) * log(N) / N
  }else if(tune.type == "HBIC"){
    df * log(n.par) * log(log(N)) / N
  }else if (tune.type == "EBIC"){
    (df * log(N) + (lfactorial(n.par) - lfactorial(df) - lfactorial(n.par - df))) / N
  }
}

## Weighted least-squares design of the M step: X = D' %x% A_l stacked over
## contexts, with observation weights w_lg.
smesh_design <- function(summary.stat.study, D_mat, w_lg, lasso.mat){

  W_vec <- list()
  for (d in lasso.mat$study.ID) {
    loc.k <- which(d == lasso.mat$study.ID)
    W_vec[[loc.k]] <- rep(w_lg[d,], each = length(summary.stat.study[[d]]$est))
  }
  W_hat <- unlist(W_vec)

  X_list <- list()
  ## Each atom is divided by the square root of the posterior mass of the
  ## clusters it spans; the 1e-5 keeps the scale finite for a cluster with no mass.
  atom.scale <- sqrt(sapply(1:nrow(D_mat), function(d){
    sum(colMeans(w_lg[, D_mat[d, ] == 1, drop = FALSE]))
  })) + 1e-5
  D_scaled <- D_mat / atom.scale
  D_sparse <- Matrix::Matrix(t(D_scaled), sparse = TRUE)
  for (d in lasso.mat$study.ID) {
    loc.k <- which(d == lasso.mat$study.ID)
    Sigma.chol <- Matrix::Diagonal(
      x = sqrt(1 / diag(summary.stat.study[[d]]$cov))
    )
    mu.mat <- Matrix::Diagonal(lasso.mat$mu.len)
    id.mu <- lasso.mat$taxa.mat[d, ]
    mu.mat <- mu.mat[id.mu, , drop = FALSE]
    A_l <- Sigma.chol %*% mu.mat

    ## New X_l = D %x% A_l
    X_list[[loc.k]] <- kronecker(D_sparse, A_l)
  }

  list(X = as.matrix(do.call(rbind, X_list)), W_hat = W_hat, atom.scale = atom.scale)
}

## abess at the given support sizes.  A vector of sizes is solved as one path,
## each size warm-started from the previous one.
abess_solve <- function(des, y, support.size){
  suppressMessages(
    abess::abess(x = des$X,
                 y = y,
                 weight = des$W_hat,
                 family = "gaussian",
                 tune.type = "bic",
                 tune.path = "sequence",
                 normalize = 0,
                 support.size = support.size,
                 fit.intercept = FALSE,
                 c.max = ABESS_CMAX,
                 important.search = ncol(des$X))
  )
}

## Loss, effects and GIC of one abess solution.  abess fits the coefficients of
## the scaled atoms; `mu` returns them on the unscaled atoms, so that the
## cluster effects are theta = mu %*% D_mat, the fit abess made.
abess_solution <- function(res_beta, des, D_mat, lasso.mat, tune.type, stage){
  G <- ncol(D_mat)
  M <- nrow(D_mat)

  resid <- as.vector(lasso.mat$Y.enlarge) - des$X %*% res_beta
  q_loss <- sum(des$W_hat * resid^2) / lasso.mat$N

  B_mat <- matrix(res_beta, nrow = lasso.mat$mu.len, ncol = M,
                  dimnames = list(lasso.mat$nonempty.id, as.character(1:M)))
  B_mat <- sweep(B_mat, 2, des$atom.scale, "/")
  theta_mat <- B_mat %*% D_mat

  df <- sum(res_beta != 0) + if (stage == "1") (G - 1) else 0
  ic <- ic_value(df, length(res_beta), lasso.mat$N, tune.type)
  list(theta_mat = theta_mat, mu = B_mat, res_beta = res_beta, q_loss = q_loss, ic = ic, GIC = gic_value(q_loss, ic))
}

## One sparse M step at one support size.  Used inside the EM iterations.
byabess_cluster <- function(summary.stat.study,
                            D_mat,
                            w_lg,
                            lasso.mat,
                            support.size,
                            tune.type = c("EBIC", "BIC", "HBIC", "KBIC"),
                            stage = c("1", "2")){

  des <- smesh_design(summary.stat.study, D_mat, w_lg, lasso.mat)
  result <- abess_solve(des, as.vector(lasso.mat$Y.enlarge), support.size)
  abess_solution(result$beta[, 1], des, D_mat, lasso.mat, tune.type, stage)
}

## The M step at every support size 0..s.max in one abess call.  Returns the GIC at
## each size (named by size) and `build(s)`, the solution at size s.
abess_path <- function(summary.stat.study, D_mat, w_lg, lasso.mat, s.max, tune.type, stage){

  des <- smesh_design(summary.stat.study, D_mat, w_lg, lasso.mat)
  sizes <- 0:s.max
  beta <- as.matrix(abess_solve(des, as.vector(lasso.mat$Y.enlarge), sizes)$beta)

  resid <- as.vector(lasso.mat$Y.enlarge) - des$X %*% beta
  q_loss <- colSums(des$W_hat * resid^2) / lasso.mat$N
  df <- colSums(beta != 0) + if (stage == "1") (ncol(D_mat) - 1) else 0
  gic <- gic_value(q_loss, ic_value(df, nrow(beta), lasso.mat$N, tune.type))
  names(gic) <- sizes

  list(gic = gic,
       build = function(s){
         abess_solution(beta[, match(s, sizes)], des, D_mat, lasso.mat, tune.type, stage)
       })
}

# =============================================================================
#  Sparse M step: exact, for a fixed cluster assignment
# =============================================================================
#  With diagonal covariances the weighted loss is a sum over features,
#    sum_k [ RSS0_k - 2 sum_g C_kg theta_kg + sum_g A_kg theta_kg^2 ],
#    A_kg = sum_l w_lg / v_lk,  C_kg = sum_l w_lg beta_lk / v_lk,
#  so the best atoms for a feature do not depend on the other features.  For each
#  feature the smallest loss with exactly m coefficients is tabulated, and a
#  dynamic program over features gives the smallest total loss at every total
#  support size.

## Precisions and weighted estimates, features x contexts.
exact_prepare <- function(summary.stat.study, lasso.mat){
  feat <- lasso.mat$nonempty.id
  ctx <- lasso.mat$study.ID
  prec <- matrix(0, length(feat), length(ctx), dimnames = list(feat, ctx))
  y <- prec
  for (d in ctx) {
    id <- names(summary.stat.study[[d]]$est)
    prec[id, d] <- 1 / diag(summary.stat.study[[d]]$cov)
    y[id, d] <- summary.stat.study[[d]]$est
  }
  list(prec = prec, py = prec * y, py2 = prec * y^2, N = lasso.mat$N,
       feat = feat, ctx = ctx)
}

exact_moments <- function(ex, w_lg){
  W <- w_lg[ex$ctx, , drop = FALSE]
  list(A = ex$prec %*% W,
       C = ex$py %*% W,
       RSS0 = drop(ex$py2 %*% rowSums(W)))
}

## Smallest total loss with exactly s coefficients, s = 0..s.max, given
## rss[k, m + 1] = smallest loss of feature k with exactly m coefficients (Inf if
## impossible).  choice[k, s + 1] is the number feature k takes on the way to s.
exact_dp <- function(rss, s.max){
  nf <- nrow(rss)
  best <- 0
  choice <- matrix(0L, nf, s.max + 1)
  for (k in seq_len(nf)) {
    v <- rss[k, ]
    len <- length(best)
    nl <- min(s.max, len - 1 + max(which(is.finite(v))) - 1) + 1
    nb <- rep(Inf, nl)
    ch <- integer(nl)
    for (m in which(is.finite(v)) - 1) {
      pos <- seq_len(len) + m
      keep <- pos <= nl
      cand <- best[keep] + v[m + 1]
      p <- pos[keep]
      b <- cand < nb[p]              # ties keep the smaller m
      nb[p[b]] <- cand[b]
      ch[p[b]] <- m
    }
    best <- nb
    choice[k, seq_len(nl)] <- ch
  }
  list(rss = best, choice = choice)
}

## Coefficients each feature takes at total support size s.
exact_allocation <- function(dp, s){
  nf <- nrow(dp$choice)
  alloc <- integer(nf)
  t <- s + 1
  for (k in rev(seq_len(nf))) {
    alloc[k] <- dp$choice[k, t]
    t <- t - alloc[k]
  }
  alloc
}

## Stage 1 basis: one atom per cluster plus one atom shared by all clusters (a
## single atom at G = 1).  For a feature, a set S of clusters takes its own level
## and the other clusters are either zero or take one shared level.
exact_stage1 <- function(ex, w_lg, G, s.max, tune.type, n.par){

  mo <- exact_moments(ex, w_lg)
  A <- mo$A; C <- mo$C; RSS0 <- mo$RSS0
  nf <- nrow(A)
  E <- A > 0                                   # clusters that can estimate the feature
  gain <- ifelse(E, C^2 / A, 0)
  S <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), G)))

  rss <- matrix(Inf, nf, G + 1); rss[, 1] <- RSS0
  opt.set <- matrix(0L, nf, G + 1)
  opt.shared <- matrix(FALSE, nf, G + 1)
  for (i in seq_len(nrow(S))) {
    s <- S[i, ]
    own <- if (any(s)) rowSums(gain[, s, drop = FALSE]) else rep(0, nf)
    m <- if (any(s)) rowSums(E[, s, drop = FALSE]) else rep(0, nf)
    for (shared in c(FALSE, TRUE)) {
      if (shared) {
        if (G == 1 || all(s)) next
        Ar <- rowSums(A[, !s, drop = FALSE]); Cr <- rowSums(C[, !s, drop = FALSE])
        ok <- Ar > 0
        val <- RSS0 - own - ifelse(ok, Cr^2 / Ar, 0)
        mm <- m + 1
      } else {
        ok <- rep(TRUE, nf)
        val <- RSS0 - own
        mm <- m
      }
      idx <- cbind(seq_len(nf), mm + 1)
      ok <- ok & val < rss[idx] - 1e-12
      idx <- idx[ok, , drop = FALSE]
      rss[idx] <- val[ok]
      opt.set[idx] <- i
      opt.shared[idx] <- shared
    }
  }

  dp <- exact_dp(rss, s.max)
  sizes <- seq_along(dp$rss) - 1
  gic <- gic_value(dp$rss / ex$N, ic_value(sizes + (G - 1), n.par, ex$N, tune.type))
  names(gic) <- sizes

  build <- function(s){
    alloc <- exact_allocation(dp, s)
    M <- if (G == 1) 1 else G + 1
    B <- matrix(0, nf, M, dimnames = list(ex$feat, as.character(1:M)))
    theta <- matrix(0, nf, G, dimnames = list(ex$feat, as.character(1:G)))
    for (k in which(alloc > 0)) {
      i <- opt.set[k, alloc[k] + 1]
      own <- S[i, ] & E[k, ]
      level <- ifelse(own, C[k, ] / A[k, ], 0)
      if (opt.shared[k, alloc[k] + 1]) {
        rest <- !S[i, ]
        b0 <- sum(C[k, rest]) / sum(A[k, rest])
        theta[k, ] <- ifelse(own, level, b0)
        B[k, G + 1] <- b0
        B[k, which(own)] <- level[own] - b0
      } else {
        theta[k, ] <- level
        B[k, which(own)] <- level[own]
      }
    }
    q_loss <- dp$rss[s + 1] / ex$N
    ic <- ic_value(s + (G - 1), n.par, ex$N, tune.type)
    list(theta_mat = theta, mu = B, q_loss = q_loss, ic = ic, GIC = gic_value(q_loss, ic))
  }

  list(gic = gic, build = build)
}

## Stage 2 basis: every nonempty subset of clusters (rows of D_mat).  For a
## feature only subsets of the clusters that can estimate it are candidates.  At
## most `s.cap` coefficients in total; the support size is chosen by GIC.
exact_stage2 <- function(ex, w_lg, D_mat, s.cap, tune.type, n.par){

  mo <- exact_moments(ex, w_lg)
  A <- mo$A; C <- mo$C; RSS0 <- mo$RSS0
  nf <- nrow(A)
  G <- ncol(D_mat)

  rss <- matrix(Inf, nf, G + 1); rss[, 1] <- RSS0
  chosen <- vector("list", nf)
  cache <- new.env()
  for (k in seq_len(nf)) {
    e <- which(A[k, ] > 0)
    if (!length(e)) next

    ## Full-rank sets of candidate patterns, shared by features with the same e.
    key <- paste(e, collapse = ",")
    if (is.null(cache[[key]])) {
      rows <- which(rowSums(D_mat[, -e, drop = FALSE]) == 0)
      P <- D_mat[rows, e, drop = FALSE]
      sets <- list()
      for (s in seq_along(e)) for (set in combn(length(rows), s, simplify = FALSE)) {
        if (qr(P[set, , drop = FALSE])$rank == s) sets[[length(sets) + 1]] <- set
      }
      cache[[key]] <- list(rows = rows, P = P, sets = sets)
    }
    cc <- cache[[key]]

    a <- A[k, e]; cv <- C[k, e]
    best <- vector("list", length(e) + 1)
    for (set in cc$sets) {
      Ds <- cc$P[set, , drop = FALSE]
      rhs <- Ds %*% cv
      b <- solve(Ds %*% (a * t(Ds)), rhs)
      r <- RSS0[k] - sum(rhs * b)
      s <- length(set)
      if (r < rss[k, s + 1] - 1e-10) {
        rss[k, s + 1] <- r
        best[[s + 1]] <- list(rows = cc$rows[set], coef = drop(b))
      }
    }
    chosen[[k]] <- best
  }

  dp <- exact_dp(rss, s.cap)
  sizes <- seq_along(dp$rss) - 1
  ic <- ic_value(sizes, n.par, ex$N, tune.type)
  gic <- gic_value(dp$rss / ex$N, ic)
  s.best <- sizes[which.min(gic)]

  alloc <- exact_allocation(dp, s.best)
  M <- nrow(D_mat)
  B <- matrix(0, nf, M, dimnames = list(ex$feat, as.character(1:M)))
  theta <- matrix(0, nf, G, dimnames = list(ex$feat, as.character(1:G)))
  for (k in which(alloc > 0)) {
    sel <- chosen[[k]][[alloc[k] + 1]]
    B[k, sel$rows] <- sel$coef
    theta[k, ] <- colSums(D_mat[sel$rows, , drop = FALSE] * sel$coef)
  }

  list(theta_mat = theta, mu = B, q_loss = dp$rss[s.best + 1] / ex$N,
       ic = ic[s.best + 1], GIC = gic[s.best + 1], s.best = s.best)
}

## Stage 1 fit with the assignment `w_lg` held fixed, at every support size
## 0..s.max.
stage1_hard_fit <- function(w_lg, lasso.mat, s.max, tune.type, G, ex){
  exact_stage1(ex, w_lg, G, s.max, tune.type, lasso.mat$n.coef)
}

## Support sizes whose GIC is kept per candidate clustering in the diagnostics.
gic_path_window <- function(s.best, s.top){
  half <- max(2, round(GIC_PATH_WINDOW * s.top))
  max(0, s.best - half):min(s.top, s.best + half)
}

## Last step of stage 1.  `visited` holds the random starts of every sparsity level
## the golden-section search evaluated.  Each distinct clustering with G nonempty
## clusters that converged starts reached at any visited level is refitted with
## its assignment held fixed at every support size 0..s.top, and the clustering
## and support size with the smallest GIC are reported.  The GIC at the end of an
## EM run is not used for this comparison: the same clustering can end its EM run
## at a much worse GIC than a fit of that clustering reaches.  If no start reached
## a clustering with G nonempty clusters, the GIC is Inf and no fit is returned.
full_search_stage1 <- function(visited,
                               summary.stat.study,
                               lasso.mat,
                               s.top,
                               tune.type,
                               G,
                               verbose,
                               ex){

  study.ID <- names(summary.stat.study)

  ## Every start at every level the golden-section search visited: its GIC at the
  ## end of its EM run and the clustering it reached (labels in study.ID order).
  starts <- do.call(rbind, lapply(visited, function(v){
    data.frame(s = v$s,
               start = seq_along(v$restart_gic),
               gic = v$restart_gic,
               converged = v$restart_converged,
               clusters = vapply(v$cluster_list, function(cl){
                 paste(cl[study.ID], collapse = " ")
               }, ""),
               stringsAsFactors = FALSE)
  }))

  ## Same clustering whatever the cluster labels.
  label <- function(cl){
    paste(match(cl[study.ID], unique(cl[study.ID])), collapse = " ")
  }
  ## Labels numbered in order of first appearance along study.ID, so every
  ## clustering is refitted under one numbering, whichever start reached it.
  canonical <- function(cl){
    setNames(match(cl[study.ID], unique(cl[study.ID])), study.ID)
  }
  assignment <- function(cl){
    w_lg <- matrix(0, nrow = length(study.ID), ncol = G,
                   dimnames = list(study.ID, as.character(1:G)))
    w_lg[cbind(seq_along(study.ID), cl[study.ID])] <- 1
    w_lg
  }
  hard_fit <- function(cl){
    stage1_hard_fit(w_lg = assignment(cl),
                    lasso.mat = lasso.mat,
                    s.max = s.top,
                    tune.type = tune.type,
                    G = G,
                    ex = ex)
  }

  found <- unlist(lapply(visited, function(v){ v$cluster_list[v$eligible] }),
                  recursive = FALSE)
  n.found <- sum(!duplicated(vapply(found, label, "")))
  found <- found[vapply(found, function(cl){ length(unique(cl)) == G }, TRUE)]
  clusterings <- lapply(found[!duplicated(vapply(found, label, ""))], canonical)
  if(verbose){
    message("      [full search] ", length(clusterings), " clusterings over s = 0-", s.top)
  }
  if (!length(clusterings)) {
    return(list(gic = Inf, n_clusterings = 0L, n_clusterings_empty = n.found))
  }

  ## GIC of every clustering at every support size; only the GIC is kept.
  gic.path <- lapply(clusterings, function(cl){ hard_fit(cl)$gic })
  cand.gic <- vapply(gic.path, min, 0)
  cand.s <- vapply(gic.path, function(g){ as.integer(names(g)[which.min(g)]) }, 1L)
  best <- which.min(cand.gic)
  s.best <- cand.s[best]

  ## Every clustering compared, best first: its smallest GIC over 0..s.top, the
  ## support size reaching it, the clustering itself (contexts x candidates) and
  ## its GIC around the selected support size (candidates x support sizes).
  ord <- order(cand.gic)
  s.keep <- gic_path_window(s.best, s.top)
  candidates <- list(gic = cand.gic[ord],
                     s = cand.s[ord],
                     clusters = matrix(unlist(lapply(clusterings[ord], function(cl){ cl[study.ID] })),
                                       nrow = length(study.ID),
                                       dimnames = list(study.ID, NULL)),
                     gic_by_s = matrix(unlist(lapply(gic.path[ord], function(g){ unname(g[as.character(s.keep)]) })),
                                       nrow = length(ord), byrow = TRUE,
                                       dimnames = list(NULL, s.keep)))
  w_lg <- assignment(clusterings[[best]])
  s.result <- hard_fit(clusterings[[best]])$build(s.best)

  ## The restart diagnostics describe the last level whose starts reached the
  ## reported clustering.
  reached <- function(v){
    v$eligible[vapply(v$cluster_list[v$eligible], label, "") == label(clusterings[[best]])]
  }
  last <- visited[[Position(function(v){ length(reached(v)) > 0 }, visited, right = TRUE)]]
  hits <- reached(last)

  return(list(mu = s.result$theta_mat,
              W = w_lg,
              Pi = colMeans(w_lg),
              gic = s.result$GIC,
              ic = s.result$ic,
              q_loss = s.result$q_loss,
              cluster_list = last$cluster_list,
              B = s.result$mu,
              restart_gic = last$restart_gic,
              restart_converged = last$restart_converged,
              selected_restart = hits[which.min(last$restart_gic[hits])],
              ## Support size stage 1 settled on.  meta_stage2() takes this as
              ## `s_start`, the largest support size it may use.
              s_start = s.best,
              s_range = c(0, s.top),
              n_clusterings = length(clusterings),
              n_clusterings_empty = n.found - length(clusterings),
              candidates = candidates,
              starts = starts))
}

# Meta-analysis
meta_stage1 <- function(summary.stat.study,
                        lasso.mat,
                        tune.type,
                        G,
                        feature.ID,
                        tol,
                        NMAX,
                        nstart,
                        verbose){

  study.ID <- names(summary.stat.study)
  L <- length(study.ID)

  ## Stage 1 atoms: one per cluster plus one shared by all clusters; a single
  ## atom at G = 1.  The same dictionary as the one `lasso.mat` was built with.
  D_mat <- if (G == 1) matrix(1, 1, 1) else rbind(diag(G), rep(1, G))

  ## Precisions and weighted estimates for the exact fixed-assignment fits.
  ex <- exact_prepare(summary.stat.study, lasso.mat)

  ## Progress: one line per support size, rewritten in place while its random
  ## starts run.
  PROG_W    <- 56
  prog_line <- function(s, sd, nstart, shift) {
    formatC(sprintf("      [s = %s | restart %d/%d] EM change %s",
                    s, sd, nstart, if (is.na(shift)) "-" else signif(shift, 3)),
            width = -PROG_W)
  }
  prog_clear <- function() {
    cat("\r", strrep(" ", PROG_W), "\r", sep = "", file = stderr())
  }

  ## Golden-section search over the support size.
  loop.search <- TRUE
  if(G == 1){
    search.vec <- round( lasso.mat$n.coef * c(1, 2 / (1 + sqrt(5)), 1 - 2 / (1 + sqrt(5)), 0) / 2 )
  }else{
    search.vec <- round( lasso.mat$n.coef * c(1, 2 / (1 + sqrt(5)), 1 - 2 / (1 + sqrt(5)), 0) / (G+2) )
  }
  search.vec.loc <- rep(TRUE, 4)
  s.top <- search.vec[1]
  visited <- list()
  gic_sort <- rep(NA, 4)

  while(loop.search){
    for(k in 1:sum(search.vec.loc)){
      s.lambda <- (search.vec[search.vec.loc])[k]

      if(L == 1){
        tune.deltas <- 1
        names(tune.deltas) <- study.ID
      }else{

        ## One entry per random start: its cluster assignment, the GIC at the end
        ## of its EM run, and whether EM met `tol`.
        cluster_list <- list()
        restart_gic <- rep(NA_real_, nstart)
        restart_converged <- rep(NA, nstart)
        for(sd in 1:nstart){
          s.lambda.local <- s.lambda

          ## Random initial assignment in which every cluster holds a context.
          set.seed(sd)
          tune.deltas <- sample(c(seq_len(G), sample.int(G, L - G, replace = TRUE)))
          names(tune.deltas) <- study.ID

          ## initial matrix
          beta_mat <- matrix(
            NA,
            nrow = length(feature.ID),
            ncol = L,
            dimnames = list(feature.ID, study.ID)
          )
          for (d in study.ID) {
            beta_mat[names(summary.stat.study[[d]]$est), d] <- summary.stat.study[[d]]$est
          }

          ## initialize mu_g and pi_g
          mu_g <- pi_g <- NULL
          for (l in 1:G) {
            mu_g <- cbind(
              mu_g,
              rowMeans(
                beta_mat[, names(tune.deltas)[tune.deltas == l], drop = FALSE],
                na.rm = TRUE
              )
            )
            pi_g <- c(pi_g, mean(tune.deltas == l))
          }
          colnames(mu_g) <- names(pi_g) <- as.character(1:G)

          ## E step: posterior membership probabilities of the contexts, contexts x G,
          ## given cluster-level effects `mu` and mixing proportions `pis`.
          e_step <- function(mu, pis) {
            log_dens <- matrix(
              NA, nrow = L, ncol = G,
              dimnames = list(colnames(beta_mat), as.character(1:G))
            )

            for (g in 1:G) {
              for (d in colnames(beta_mat)) {
                mu.tmp <- mu[!is.na(beta_mat[, d]), g]
                mu.tmp[is.na(mu.tmp)] <- 0
                log_dens[d, g] <- mvn_density(
                  x = beta_mat[!is.na(beta_mat[, d]), d],
                  mu = mu.tmp,
                  Sigma = summary.stat.study[[d]]$cov
                )
              }
            }

            ## apply() returns a bare vector when G == 1, so the shape is rebuilt.
            w_raw <- apply(log_dens, 1, function(d) {
              log_weighted_normalize(log_vals = d, weights = pis)
            })
            matrix(w_raw, nrow = L, ncol = G, byrow = TRUE,
                   dimnames = list(rownames(log_dens), as.character(1:G)))
          }

          iter <- 0
          converged <- FALSE
          em.shift <- NA_real_
          w_lg <- e_step(mu_g, pi_g)

          repeat {
            iter <- iter + 1

            ## M step
            pi_h <- colMeans(w_lg)
            s.result <- byabess_cluster(
              summary.stat.study = summary.stat.study,
              D_mat = D_mat,
              w_lg = w_lg,
              lasso.mat = lasso.mat,
              support.size = s.lambda.local,
              tune.type = tune.type,
              stage = "1"
            )

            ## Cluster-level effects, features x G.
            mu_h <- s.result$theta_mat

            ## E step with the updated mixing proportions and cluster-level effects.
            w_h <- e_step(mu_h, pi_h)

            ## Convergence, once two constrained fits exist: the posterior membership
            ## probabilities and the scaled cluster-level effects change by at most
            ## `tol`, and no context changes its most probable cluster.
            stop.em <- FALSE
            if (iter >= 2) {
              d.w <- max(abs(w_h - w_lg))
              d.theta <- max(abs(mu_h - mu_g) / (1 + pmax(abs(mu_h), abs(mu_g))),
                             na.rm = TRUE)
              em.shift <- max(d.w, d.theta)
              stop.em <- d.w <= tol && d.theta <= tol &&
                all(apply(w_h, 1, which.max) == apply(w_lg, 1, which.max))
            }
            if (verbose) {
              cat("\r", prog_line(s.lambda.local, sd, nstart, em.shift),
                  sep = "", file = stderr())
            }
            pi_g <- pi_h
            mu_g <- mu_h
            if (stop.em) {
              converged <- TRUE
              break
            }
            if (iter >= NMAX) {
              warning(sprintf(
                "The EM algorithm did not converge within NMAX iterations at s = %s.",
                s.lambda.local
              ))
              break
            }
            w_lg <- w_h
          }

          cluster_list[[sd]] <-   apply(w_lg, 1, which.max)
          restart_gic[sd] <- s.result$GIC
          restart_converged[sd] <- converged
        }

        ## All restarts for this sparsity level are done: clear the live line
        ## and commit one permanent line showing where it ended.
        if (verbose) {
          prog_clear()
          message(prog_line(s.lambda.local, nstart, nstart, em.shift))
        }

        ## Converged starts are eligible; if no start converged at this support
        ## size, all starts are, with a warning.
        eligible <- which(restart_converged %in% TRUE)
        if (!length(eligible)) {
          eligible <- seq_len(nstart)
          warning(sprintf(
            "No random start converged at s = %s; the unconverged starts are used.",
            s.lambda))
        }
        visited[[length(visited) + 1]] <- list(s = s.lambda,
                                               cluster_list = cluster_list,
                                               restart_gic = restart_gic,
                                               restart_converged = restart_converged,
                                               eligible = eligible)

        ## The eligible start with the smallest GIC, among those whose clustering
        ## has G nonempty clusters when there are any.
        full <- eligible[vapply(cluster_list[eligible], function(cl){ length(unique(cl)) == G }, TRUE)]
        pool <- if (length(full)) full else eligible
        best_start <- pool[which.min(restart_gic[pool])]
        tune.deltas <- cluster_list[[best_start]]

        w_raw <- sapply(tune.deltas, function(d){
          dd <- rep(0, G)
          dd[d] <- 1
          dd
        })
        w_lg <- matrix(w_raw, nrow = L, ncol = G, byrow = TRUE,
                       dimnames = list(names(tune.deltas), as.character(1:G)))

        ## GIC of the best start's clustering at this support size, with its
        ## assignment held fixed.  This is the value the golden-section search
        ## compares across support sizes.
        hf <- stage1_hard_fit(w_lg = w_lg,
                              lasso.mat = lasso.mat,
                              s.max = s.lambda,
                              tune.type = tune.type,
                              G = G,
                              ex = ex)
        s.result <- list(GIC = unname(hf$gic[length(hf$gic)]))
      }

      ct <- which(search.vec == s.lambda)
      gic_sort[ct] <- s.result$GIC
    }

    ## Golden-section step.
    min.gic.id <- which.min(gic_sort)[1]
    if(min.gic.id == 1 | min.gic.id == 2){
      if(abs(search.vec[1] - search.vec[2]) <= 2){
        loop.search <- FALSE
      }else{
        search.vec[3:4] <- search.vec[2:3]
        search.vec[2] <- search.vec[1] + round((1 - 2 / (1 + sqrt(5))) * (search.vec[4] - search.vec[1]))
        gic_sort[3:4] <- gic_sort[2:3]
        gic_sort[2] <- NA
        search.vec.loc <- c(FALSE, TRUE, FALSE, FALSE)
      }
    }else{
      if(abs(search.vec[3] - search.vec[4]) <= 2){
        loop.search <- FALSE
      }else{
        search.vec[1:2] <- search.vec[2:3]
        search.vec[3] <- search.vec[1] + round((2 / (1 + sqrt(5))) * (search.vec[4] - search.vec[1]))
        gic_sort[1:2] <- gic_sort[2:3]
        gic_sort[3] <- NA
        search.vec.loc <- c(FALSE, FALSE, TRUE, FALSE)
      }
    }
  }

  return(full_search_stage1(visited = visited,
                            summary.stat.study = summary.stat.study,
                            lasso.mat = lasso.mat,
                            s.top = s.top,
                            tune.type = tune.type,
                            G = G,
                            verbose = verbose,
                            ex = ex))
}

## Stage 2: with the hard cluster assignment `w_lg` from stage 1 held fixed, the
## sharing patterns are selected on the 2^G - 1 subset basis at every support
## size 0..s_start, where s_start is the support size stage 1 selected.
meta_stage2 <- function(summary.stat.study,
                        lasso.mat,
                        tune.type,
                        D_mat,
                        w_lg,
                        s_start){

  ex <- exact_prepare(summary.stat.study, lasso.mat)

  if (ncol(D_mat) <= EXACT_STAGE2_MAX_G) {
    s.result <- exact_stage2(ex = ex,
                             w_lg = w_lg,
                             D_mat = D_mat,
                             s.cap = s_start,
                             tune.type = tune.type,
                             n.par = lasso.mat$n.coef)
    s.best <- s.result$s.best
  } else {
    path <- abess_path(summary.stat.study = summary.stat.study,
                       D_mat = D_mat,
                       w_lg = w_lg,
                       lasso.mat = lasso.mat,
                       s.max = s_start,
                       tune.type = tune.type,
                       stage = "2")
    s.best <- as.integer(names(path$gic)[which.min(path$gic)])
    s.result <- path$build(s.best)
  }

  return(list(mu = s.result$theta_mat,
              B = s.result$mu,
              W = w_lg,
              Pi = colMeans(w_lg),
              gic = s.result$GIC,
              ic = s.result$ic,
              q_loss = s.result$q_loss,
              s.lambda = s.best,
              s_range = c(0, s_start)))
}

## Log density of a normal distribution with diagonal covariance.
mvn_density <- function(x, mu, Sigma) {
  n <- length(mu)
  centered <- x - mu
  log_det_Sigma <- determinant(Sigma, logarithm = TRUE)$modulus
  mahalanobis_sq <- sum(centered^2 / diag(Sigma))
  log_density <- -0.5 * (n * log(2 * pi) + log_det_Sigma + mahalanobis_sq)
  return(as.numeric(log_density))
}

log_weighted_normalize <- function(log_vals, weights) {
  if (length(log_vals) != length(weights)) {
    stop("log_vals and weights must have the same length")
  }
  if (abs(sum(weights) - 1) > 1e-6) {
    warning("Weights do not sum to 1; normalizing them.")
    weights <- weights / sum(weights)
  }
  log_weighted <- log(weights) + log_vals
  log_max <- max(log_weighted)
  stabilized <- log_weighted - log_max
  unnormalized <- exp(stabilized)
  normalized_weights <- unnormalized / sum(unnormalized)
  return(normalized_weights)
}

## Memory guard for Stage 2 solved by abess (G > EXACT_STAGE2_MAX_G).  Its design
## is dense, with G rows per context-feature estimate and one column per
## (nonempty cluster subset, feature), so it grows as G 2^G.  The working memory
## is taken as three times the design; the fit stops before allocation when that
## exceeds getOption("miMeta.max.stage2.gb", 8) GB.
check_stage2_memory <- function(summary.stat.study, G) {
  max.gb <- getOption("miMeta.max.stage2.gb", 8)
  if (!is.numeric(max.gb) || length(max.gb) != 1 || is.na(max.gb) || max.gb <= 0) {
    stop("`options(miMeta.max.stage2.gb)` must be a single positive number of GB.", call. = FALSE)
  }
  n.rows <- G * sum(vapply(summary.stat.study, function(d) length(d$est), numeric(1)))
  n.cols <- (2^G - 1) * length(unique(unlist(lapply(summary.stat.study, function(d) names(d$est)))))
  design.gb <- 8 * n.rows * n.cols / 1024^3
  working.gb <- 3 * design.gb
  if (working.gb > max.gb) {
    stop(sprintf(paste0(
      "The full Stage 2 subset basis is estimated to require %.1f GB of working memory. ",
      "Fit a smaller G, reduce the feature set, or increase the configured memory limit ",
      "(options(miMeta.max.stage2.gb = ), currently %s GB)."), working.gb, format(max.gb)),
      call. = FALSE)
  }
  invisible(working.gb)
}

## Unpenalized refit of the cluster-level effects on the selected patterns.
##
## For feature k with selected atoms S (the rows of D_mat where B[k, ] != 0), the
## cluster effects are the weighted least-squares fit constrained to the span of
## those atoms:
##   theta_k = D_S' (D_S A_k D_S')^+ D_S c_k,
##   A_k = diag(sum_l w_lg / v_lk),   c_k = sum_l w_lg beta_lk / v_lk,
## with W the hard context-by-cluster membership.
refit_effects <- function(summary.stat.study, W, B, D_mat) {
  ctx <- rownames(W)
  feat <- rownames(B)
  G <- ncol(W)
  est <- sapply(ctx, function(d) summary.stat.study[[d]]$est[feat])
  var <- sapply(ctx, function(d) {
    v <- diag(summary.stat.study[[d]]$cov)
    names(v) <- rownames(summary.stat.study[[d]]$cov)
    v[feat]
  })
  est <- matrix(est, nrow = length(feat), dimnames = list(feat, ctx))
  var <- matrix(var, nrow = length(feat), dimnames = list(feat, ctx))
  prec <- ifelse(is.na(var), 0, 1 / var)
  y    <- ifelse(is.na(est), 0, est)
  A <- prec %*% W            # feature x cluster: sum_l w_lg / v_lk
  C <- (prec * y) %*% W      # feature x cluster: sum_l w_lg beta_lk / v_lk

  theta <- matrix(0, length(feat), G, dimnames = list(feat, colnames(W)))
  for (k in seq_along(feat)) {
    sel <- B[k, ] != 0
    if (!any(sel)) next
    Ds <- D_mat[sel, , drop = FALSE]
    theta[k, ] <- t(Ds) %*% MASS::ginv(Ds %*% diag(A[k, ], nrow = G) %*% t(Ds)) %*%
      Ds %*% C[k, ]
  }
  theta
}

## Posterior membership of each context under the fitted mixture: the E-step of
## the clustering, evaluated once at the reported effects and mixing proportions.
posterior_membership <- function(summary.stat.study, effects, mixing) {
  ctx <- names(summary.stat.study)
  G <- ncol(effects)
  post <- t(sapply(ctx, function(d) {
    x  <- summary.stat.study[[d]]$est
    ld <- sapply(seq_len(G), function(g) {
      mu <- effects[names(x), g]
      mu[is.na(mu)] <- 0
      mvn_density(x = x, mu = mu, Sigma = summary.stat.study[[d]]$cov)
    })
    log_weighted_normalize(log_vals = ld, weights = mixing)
  }))
  post <- matrix(post, nrow = length(ctx), dimnames = list(ctx, colnames(effects)))
  post
}
