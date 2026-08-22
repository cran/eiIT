# ============================================================
# Internal functions — not exported
# Naming convention: .function_name()
# ============================================================

# ---- Input validation ---------------------------------------------

# Validate inputs to ei_it()
.validate_inputs <- function(X, Y, m.bound, census.changes,
                             init, lambda, confidence, ci.method, B) {

  if (!is.matrix(X) || !is.numeric(X))
    stop("`votes.election1` must be a numeric matrix.", call. = FALSE)
  if (!is.matrix(Y) || !is.numeric(Y))
    stop("`votes.election2` must be a numeric matrix.", call. = FALSE)
  if (nrow(X) != nrow(Y))
    stop("`votes.election1` and `votes.election2` must have the same number of rows (subtables).",
         call. = FALSE)
  if (ncol(X) < 2L)
    stop('At least two options/groups/parties/columns are required in `votes.election1`.',
         call. = FALSE)
  if (ncol(Y) < 2L)
    stop('At least to options/groups/parties/columns are required in `votes.election2`.',
         call. = FALSE)
  if (min(X,Y) < 0L) stop('Negative counts are not allowed in arguments `votes.election1` and `votes.election2`.',
                          call. = FALSE)

  if (!is.null(m.bound)) {
    if (!is.numeric(m.bound) || length(m.bound) != 1 || m.bound <= 0)
      stop("`m.bound` must be a single positive number.", call. = FALSE)
  }

  if (!(census.changes[1L] %in% c("adjust", "raw", "regular", "ordinary", "semifull", "enriched",
                                       "simultaneous", "full", "gold")))
    stop('The value set for argument `census.changes` is not allowed. The only allowed strings for `census.changes` are "adjust", "raw", "simultaneous", "regular", "ordinary", "enriched", "semifull", "full" and "gold".',
         call. = FALSE)
  if (census.changes[1L] %in% c("semifull", "simultaneous", "full", "fullreverse", "gold")){
    if (!identical(round(rowSums(X)), round(rowSums(Y)))){
      texto <- paste0('The number of voters (electors) in `votes.election1` and ',
                      '`votes.election2` differ (in at least a unit). This is not ',
                      'allowed in a \"', census.changes[1L], '\" scenario.')
      stop(texto, call. = FALSE)
    }
  }

  if (is.character(init)) {
    if (!init %in% c("uniform", "random"))
      stop('`init` must be "uniform", "random", or an R x C (R1 x C2) matrix.',
           call. = FALSE)
  } else {
    mat <- tryCatch(as.matrix(init), error = function(e)
      stop('`init` must be "uniform", "random", or an R x C (R1 x C2) matrix.',
           call. = FALSE))
    if (any(mat < 0))
      stop('User-supplied `init` matrix must be non-negative.', call. = FALSE)
    if ((census.changes[1L] %in% c("raw", "regular", "ordinary", "enriched"))){
      if (nrow(mat) != ncol(X) || ncol(mat) != ncol(Y) ||
          nrow(mat) != (ncol(X) + 1) || ncol(mat) != (ncol(Y) + 1) )
        stop('User-supplied `init` matrix must have dimensions R x C (R1 x C2)',
             call. = FALSE)
    }
    if ((census.changes[1L] %in% c("adjust", "semifull", "simultaneous", "full", "gold"))){
      if (nrow(mat) != ncol(X) || ncol(mat) != ncol(Y))
        stop('User-supplied `init` matrix must have dimensions R x C', call. = FALSE)
    }
  }

  if (!is.numeric(lambda) || length(lambda) != 1 || lambda < 0)
    stop("`lambda` must be a non-negative scalar.", call. = FALSE)

  if (!is.null(confidence)){
    if (!is.numeric(confidence) || length(confidence) != 1 || confidence <= 0 || confidence >= 1)
      stop("`confidence` must be a scalar in the interval (0, 1), e.g. 0.95.", call. = FALSE)
  }
  if (!is.null(confidence)) {
    if (!ci.method %in% c("kkt", "bootstrap"))
      stop('`ci.method` must be "kkt" or "bootstrap".',call. = FALSE)
  if (ci.method == "bootstrap") {
      if (!is.numeric(B) || length(B) != 1 || B < 1 || B != round(B))
        stop("`B` must be a single positive integer.", call. = FALSE)
      if (B < 100)
      warning("`B` is very small; confidence intervals may be unstable. ",
              "Consider using at least B = 200.", call. = FALSE)
    }
  }

  invisible(NULL)
}

# ---- Utility ------------------------------------------------------

# Null-coalescing operator
`%||%` <- function(a, b) if (!is.null(a)) a else b

#---- Net voters ---------------------------------------------------------------
# Function to compute net entries and exits. Generates the final origin and destination matrices,
# including if it is the case net entries and exits
.compute_net_voters <- function(x0, y0, scenario){
  NET_ENTRIES <- NET_EXITS <- rep(0L, nrow(x0))
  x <- x0
  y <- y0

  if (scenario != "adjust"){
    # Estimation of net entries/exits in the election census
    d <- rowSums(y) - rowSums(x)
    if (any(d != 0L)) {
      NET_ENTRIES[d > 0L] <- d[d > 0L]
      NET_EXITS[d < 0L] <- -d[d < 0L]
    }

    # Net entries and exits
    if (sum(NET_ENTRIES) > 0L){
      x <- cbind(x, NET_ENTRIES)
    }
    if (sum(NET_EXITS) > 0L){
      y <- cbind(y0, NET_EXITS)
    }
  }

  return(list("x" = x, "y" = y))
}

# ---- Initialisation -----------------------------------------------
# Build the initial P matrix

.make_init <- function(init, R, C, R1, C2, census.changes) {
  if (is.character(init) && init == "uniform") {
    return(matrix(1 / C, nrow = R, ncol = C))
  }
  if (is.character(init) && init == "random") {
    raw <- matrix(stats::runif(R * C, 0.05, 1), nrow = R)
    return(raw / rowSums(raw))
  }
  # user-supplied matrix: already validated in .validate_inputs()
  mat <- as.matrix(init)
  mat <- mat / rowSums(mat)
  # including apriori values for net and exit voters, if necessary
  if (nrow(mat) < R) mat[R + 1L, ] <- 1/C
  if (ncol(mat) < C) mat[, C + 1L] <- 1/(C*R)
  if (R > R1 && C > C2 && census.changes == "raw"){
    mat[R, C] <- 0
  }
  if (R > R1 && C > C2 && census.changes == "regular"){
    mat[R, C] <- mat[R - 1, C] <- 0
  }
  if (R == R1 && C > C2 && census.changes == "regular"){
    mat[R, C] <- 0
  }
  if (R > R1 && C > C2 && census.changes == "ordinary"){
    mat[R, C] <- mat[R, C - 1] <- 0
  }
  if (R > R1 && C == C2 && census.changes == "ordinary"){
    mat[R, C] <- 0
  }
  if (R == R1 && C == C2 && census.changes == "enriched"){
    mat[R, C] <- 0
  }
  if (R == R1 && C > C2 && census.changes == "enriched"){
    mat[R, C] <- mat[R, C - 1] <- 0
  }
  if (R > R1 && C == C2 && census.changes == "enriched"){
    mat[R, C] <- mat[R - 1, C] <- 0
  }
  if (R > R1 && C > C2 && census.changes == "enriched"){
    mat[R, C] <- mat[R - 1, C] <- mat[R, C - 1] <- mat[R - 1, C - 1] <- 0
  }
  if (census.changes == "semifull"){
    mat[R, C] <- 0
  }
  if (census.changes == "full"){
    mat[R, C] <- mat[R - 1, C] <-0
  }
  if (census.changes == "gold"){
    mat[R, C] <- mat[R - 1, C] <- mat[R, C - 1] <- mat[R - 1, C - 1] <- 0
  }
  mat <- mat / rowSums(mat)
  return(mat)
}

# ---- Global optimisation ------------------------------------------
# Fit the global GME transition matrix

.fit_global <- function(X, Y, P.init, m.bound, n, R, C, opts, census.changes, R1, C2, ci) {

  n.p      <- R * C
  n.v      <- n * C
  n.params <- n.p + n.v

  # Jacobian of equality constraints: constant, precomputed once
  JAC <- .make_jac_global(X, m.bound, n, R, C, n.p, n.params)

  # bounds
  lb     <- c(rep(1e-8, n.p),    rep(1e-8, n.v))
  ub     <- c(rep(1 - 1e-8, n.p), rep(1 - 1e-8, n.v))
  if (R > R1 && C > C2 && census.changes == "raw"){
    lb[R*C] <- ub[R*C] <- 0
    P.init[R, C] <- 0
  }
  if (R > R1 && C > C2 && census.changes == "regular"){
    lb[R*C] <- ub[R*C] <- 0
    lb[R*C - 1] <- ub[R*C - 1] <- 0
    P.init[R, C] <- P.init[R - 1, C] <- 0
  }
  if (R == R1 && C > C2 && census.changes == "regular"){
    lb[R*C] <- ub[R*C] <- 0
    P.init[R, C] <- 0
  }
  if (R > R1 && C > C2 && census.changes == "ordinary"){
    lb[R*C] <- ub[R*C] <- 0
    lb[(C - 2)*R + R] <- ub[(C - 2)*R + R] <- 0
    P.init[R, C] <- P.init[R, C - 1 ] <- 0
  }
  if (R > R1 && C == C2 && census.changes == "ordinary"){
    lb[R*C] <- ub[R*C] <- 0
    P.init[R, C] <- 0
  }
  if (R == R1 && C == C2 && census.changes == "enriched"){
    lb[R*C] <- ub[R*C] <- 0
    P.init[R, C] <- 0
  }
  if (R == R1 && C > C2 && census.changes == "enriched"){
    lb[R*C] <- ub[R*C] <- 0
    lb[(C - 2)*R + R] <- ub[(C - 2)*R + R] <- 0
    P.init[R, C] <- P.init[R, C - 1 ] <- 0
  }
  if (R > R1 && C == C2 && census.changes == "enriched"){
    lb[R*C] <- ub[R*C] <- 0
    lb[(C - 1)*R + R - 1] <- ub[(C - 1)*R + R - 1] <- 0
    P.init[R, C] <- P.init[R - 1, C] <- 0
  }
  if (R > R1 && C > C2 && census.changes == "enriched"){
    lb[R*C] <- ub[R*C] <- 0
    lb[(C - 1)*R + R - 1] <- ub[(C - 1)*R + R - 1] <- 0
    lb[(C - 2)*R + R] <- ub[(C - 2)*R + R] <- 0
    lb[(C - 2)*R + R - 1] <- ub[(C - 2)*R + R - 1] <- 0
    P.init[R, C] <- P.init[R - 1, C] <- P.init[R - 1, C - 1] <- P.init[R, C - 1] <-0
  }
  if (census.changes == "semifull"){
    lb[R*C] <- ub[R*C] <- 0
    P.init[R, C] <- 0
  }
  if (census.changes == "full"){
    lb[R*C] <- ub[R*C] <- 0
    lb[(C - 1)*R + R - 1] <- ub[(C - 1)*R + R - 1] <- 0
    P.init[R, C] <- P.init[R - 1, C] <- 0
  }
  if (census.changes == "gold"){
    lb[R*C] <- ub[R*C] <- 0
    lb[(C - 1)*R + R - 1] <- ub[(C - 1)*R + R - 1] <- 0
    lb[(C - 2)*R + R] <- ub[(C - 2)*R + R] <- 0
    lb[(C - 2)*R + R - 1] <- ub[(C - 2)*R + R - 1] <- 0
    P.init[R, C] <- P.init[R - 1, C] <- P.init[R - 1, C - 1] <- P.init[R, C - 1] <-0
  }

  # Starting point: vectorised P.init + v = 0.5 (zero error)
  P.init <- P.init/rowSums(P.init)
  theta0 <- c(as.vector(P.init), rep(0.5, n.v))

  res <- nloptr::nloptr(
    x0            = theta0,
    eval_f        = function(th) .gme_obj(th, n.p, n.params),
    eval_grad_f   = function(th) .gme_grad(th, n.p, n.params),
    lb = lb, ub = ub,
    eval_g_eq     = function(th) .gme_eq_global(th, X, Y, m.bound, n.p, n, R, C),
    eval_jac_g_eq = function(th) JAC,
    opts          = opts
  )

  result <- list(
                  P         = matrix(res$solution[seq_len(n.p)], nrow = R, ncol = C),
                  obj.value = res$objective,
                  message   = res$message,
                  lb        = lb,
                  ub        = ub
                )

  if (ci) {
    kkt <- .compute_se_kkt(res$solution, X, m.bound, n, R, C, n.p, n.params)
    result$se    <- kkt$se
    result$Sigma <- kkt$Sigma
    result$lambda <- kkt$lambda
    result$mu     <- kkt$mu
  }

  result

}

# --- Standard errors ----------------------------------------------
# Recover KKT multipliers and compute asymptotic standard errors
.compute_se_kkt <- function(solution, X, m_bound, n, R, C, n_p, n_params) {

  # --- recover primal variables ---
  p_hat <- pmax(solution[seq_len(n_p)],              1e-12)
  v_hat <- pmax(pmin(solution[(n_p + 1):n_params], 1 - 1e-12), 1e-12)

  P_hat <- matrix(p_hat, nrow = R, ncol = C)
  V_hat <- matrix(v_hat, nrow = n, ncol = C)

  # --- recover lambda (n x C) from KKT: d L / d v_ik = 0 ---
  # -log(v_ik) + log(1-v_ik) + 2m * lambda_ik = 0
  # implying lambda_ik = log(v_ik/(1-v_ik)) / (2m)
  lambda <- log(V_hat / (1 - V_hat)) / (2 * m_bound)

  # --- recover mu (R) from KKT: d L / d p_jk = 0, averaged over k ---
  # mu_j = log(p_jk) + 1 + sum_i lambda_ik * x_ij  (for any k)
  # X %*% lambda: (n x R)^T %*% (n x C) done as t(X) %*% lambda -> R x C
  XtL <- t(X) %*% lambda   # R x C: [j,k] = sum_i x_ij * lambda_ik
  mu  <- rowMeans(log(P_hat) + 1 + XtL)   # average over k, length R

  # --- build Schur complement S = diag(1/p) - H_pl * diag(v(1-v)/4m^2) * H_pl' ---
  #
  # H_pl is (R*C x n*C): [p_jk row, v_ik col] = -x_ij
  # Stored column-major: p_jk at index (k-1)*R+j, v_ik at index (k-1)*n+i
  #
  # Key insight: H_pl * diag(w) * H_pl' is block-diagonal in k:
  #   for each k: sum_i w_ik * x_i x_i'  (outer products, R x R block)
  # where w_ik = v_ik*(1-v_ik) / (4*m^2)

  W <- V_hat * (1 - V_hat) / (4 * m_bound^2)   # n x C weights

  # Build S block by block (R*C x R*C, but block-diagonal in k)
  # Off-diagonal blocks (different k, different k') are zero because
  # lambda_ik and lambda_ik' share no p variables
  S <- matrix(0, nrow = n_p, ncol = n_p)

  for (k in seq_len(C)) {
    idx_k <- ((k - 1) * R + 1):(k * R)   # indices of p_1k..p_Rk in p_hat

    # Weighted outer product: sum_i w_ik * x_i %o% x_i  (R x R)
    w_k   <- W[, k]                        # length n
    XwX_k <- t(X) %*% (X * w_k)           # R x R

    # Diagonal block of S for column k
    S[idx_k, idx_k] <- diag(1 / p_hat[idx_k]) - XwX_k
  }

  # --- invert S to get asymptotic covariance ---
  Sigma <- tryCatch(
    solve(S) / n,
    error = function(e) {
      warning("Schur complement is singular; falling back to diagonal approximation.",
              call. = FALSE)
      diag(p_hat / n)   # fallback: diag approx
    }
  )

  se <- matrix(sqrt(pmax(diag(Sigma), 0)), nrow = R, ncol = C)

  list(
    se     = se,
    Sigma  = Sigma,
    lambda = lambda,
    mu     = mu
  )
}

# ---- Local optimisation -------------------------------------------
# Fit all local GME matrices Pi

.fit_local_all <- function(X, Y, global.result, m.bound, lambda, n, R, C, opts) {

  lapply(seq_len(n), function(i) {
    .fit_local_one(
      x.i           = matrix(X[i, ], nrow = 1),
      y.i           = Y[i, ],
      global.result = global.result,
      m.bound       = m.bound,
      lambda        = lambda,
      R             = R,
      C             = C,
      opts          = opts
    )
  })
}

# ---- Local optimisation -------------------------------------------
# Fit a single local GME matrix Pi for subtable i
#
# Maximises H(p_i, v_i) - lambda * KL(p_i || P_prior).

.fit_local_one <- function(x.i, y.i, global.result, m.bound, lambda, R, C, opts) {

  n.p.loc <- R * C
  n.v.loc <- C
  n.loc   <- n.p.loc + n.v.loc

  p.prior.vec <- as.vector(pmax(global.result$P, 1e-12))

  # Jacobian — constant for fixed x_i
  JAC_LOC <- .make_jac_local(as.vector(x.i), m.bound, R, C)

  theta0 <- c(as.vector(global.result$P), rep(0.5, n.v.loc))
  lb     <- c(global.result$lb[seq(n.p.loc)], rep(1e-8, n.v.loc))
  ub     <- c(global.result$ub[seq(n.p.loc)], rep(1 - 1e-8, n.v.loc))

  res <- nloptr::nloptr(
    x0            = theta0,
    eval_f        = function(th)
      .gme_obj_local(th, n.p.loc, n.loc, p.prior.vec, lambda),
    eval_grad_f   = function(th)
      .gme_grad_local(th, n.p.loc, n.loc, p.prior.vec, lambda),
    lb = lb, ub = ub,
    eval_g_eq     = function(th)
      .gme_eq_local(th, x.i, y.i, m.bound, n.p.loc, R, C),
    eval_jac_g_eq = function(th) JAC_LOC,
    opts          = opts
  )

  matrix(res$solution[seq_len(n.p.loc)], nrow = R, ncol = C)
}


# ---- Objective and gradient functions -----------------------------
# GME objective (global): -(H_p + H_v), nloptr minimises

.gme_obj <- function(theta, n.p, n.params) {
  p <- pmax(theta[seq_len(n.p)],              1e-12)
  v <- pmax(pmin(theta[(n.p + 1):n.params], 1 - 1e-12), 1e-12)
  -(- sum(p * log(p)) - sum(v * log(v) + (1-v) * log(1-v)))
}

# Gradient of .gme_obj
.gme_grad <- function(theta, n.p, n.params) {
  p <- pmax(theta[seq_len(n.p)],              1e-12)
  v <- pmax(pmin(theta[(n.p + 1):n.params], 1 - 1e-12), 1e-12)
  c(log(p) + 1, log(v) - log(1 - v))
}

# GME objective (local): -(H_p + H_v) + lambda * KL(p || p_prior)
.gme_obj_local <- function(theta, n.p.loc, n.loc, p.prior.vec, lambda) {
  p  <- pmax(theta[seq_len(n.p.loc)],             1e-12)
  v  <- pmax(pmin(theta[(n.p.loc + 1):n.loc], 1 - 1e-12), 1e-12)
  H  <- -sum(p * log(p)) - sum(v * log(v) + (1-v) * log(1-v))
  kl <- sum(p * log(p / p.prior.vec))
  -H + lambda * kl
}

# Gradient of .gme_obj_local
.gme_grad_local <- function(theta, n.p.loc, n.loc, p.prior.vec, lambda) {
  p  <- pmax(theta[seq_len(n.p.loc)],             1e-12)
  v  <- pmax(pmin(theta[(n.p.loc + 1):n.loc], 1 - 1e-12), 1e-12)
  gp <- (log(p) + 1) + lambda * (log(p / p.prior.vec) + 1)
  gv <- log(v) - log(1 - v)
  c(gp, gv)
}

# ---- Equality constraint functions --------------------------------
# Equality constraints (global):
#   data:   y_ik - sum_j(x_ij * p_jk) - m*(1-2*v_ik) = 0   [n*C rows]
#   Markov: sum_k p_jk - 1 = 0                               [R rows]

.gme_eq_global <- function(theta, X, Y, m.bound, n.p, n, R, C) {
  P <- matrix(theta[seq_len(n.p)],  nrow = R, ncol = C)
  v <- matrix(theta[(n.p + 1):(n.p + n * C)], nrow = n, ncol = C)
  e <- m.bound * (1 - 2 * v)
  c(as.vector(Y - X %*% P - e),
    rowSums(P) - 1)
}

# Equality constraints (local, single subtable i):
#   data:   y_ik - x_i %*% P_i - m*(1-2*v_k) = 0   [C rows]
#   Markov: rowSums(P_i) - 1 = 0                     [R rows]

.gme_eq_local <- function(theta, x.i, y.i, m.bound, n.p.loc, R, C) {
  P.loc <- matrix(theta[seq_len(n.p.loc)], nrow = R, ncol = C)
  v     <- theta[(n.p.loc + 1):(n.p.loc + C)]
  e     <- m.bound * (1 - 2 * v)
  c(as.vector(y.i - as.vector(x.i %*% P.loc) - e),
    rowSums(P.loc) - 1)
}


# ---- Jacobian functions (analytic, constant) ----------------------

# Jacobian of equality constraints (global)
.make_jac_global <- function(X, m.bound, n, R, C, n.p, n.params) {
  J <- matrix(0.0, nrow = n * C + R, ncol = n.params)

  for (k in seq_len(C)) {
    for (i in seq_len(n)) {
      row.idx <- (k - 1) * n + i
      # derivatives w.r.t. p_jk
      for (j in seq_len(R))
        J[row.idx, (k - 1) * R + j] <- -X[i, j]
      # derivative w.r.t. v_ik
      J[row.idx, n.p + (k - 1) * n + i] <- 2 * m.bound
    }
  }

  # Markov constraints
  for (j in seq_len(R))
    for (k in seq_len(C))
      J[n * C + j, (k - 1) * R + j] <- 1

  J
}

# Jacobian of equality constraints (local, single subtable)
#
# Dimensions: (C + R) x (R*C + C)
#
# Data block [row k]:
#   d/d p_jk = -x_ij
#   d/d v_k  = +2*m_bound
#
# Markov block [row C + j]:
#   d/d p_jk = 1  for all k
#

.make_jac_local <- function(x.i, m.bound, R, C) {
  n.p.loc <- R * C
  J <- matrix(0.0, nrow = C + R, ncol = n.p.loc + C)

  for (k in seq_len(C)) {
    for (j in seq_len(R))
      J[k, (k - 1) * R + j] <- -x.i[j]
    J[k, n.p.loc + k] <- 2 * m.bound
  }

  for (j in seq_len(R))
    for (k in seq_len(C))
      J[C + j, (k - 1) * R + j] <- 1

  J
}

# ---- IPF ----------------------
.ipf <- function(matriz, vector.fila, vector.columna, tol = 0.000001, max.iter = 1000){

  nc <- length(vector.columna)
  nf <- length(vector.fila)
  vector.fila1 <- rowSums(matriz)
  R1 <- diag(as.vector(vector.fila)) %*% (diag(as.vector(1/vector.fila1)))
  R1[is.nan(R1)] <- 0L
  R1[is.infinite(R1)] <- 1L
  # R1 <- diag(as.vector(vector.fila)) %*% MASS::ginv(diag(as.vector(vector.fila1)))
  X1 <- R1 %*% matriz
  vector.columna1 <- colSums(X1)
  S1 <- diag(as.vector(vector.columna)) * (diag(as.vector(1/vector.columna1)))
  S1[is.nan(S1)] <- 0L
  S1[is.infinite(S1)] <- 1L
  # S1 <-  diag(as.vector(vector.columna)) * ginv(diag(as.vector(vector.columna1)))
  X2 <- X1 %*% S1
  # dif <- max(abs(X2 - matriz))
  dif <- max(abs(X2 - matriz), na.rm = TRUE)

  iter <- 0
  while (dif > tol && iter < max.iter){
    matriz <- X2
    vector.fila1 <- rowSums(matriz)
    R1 <- diag(as.vector(vector.fila)) %*% (diag(as.vector(1/vector.fila1)))
    R1[is.nan(R1)] <- 0L
    R1[is.infinite(R1)] <- 1L
    #   R1 <- diag(as.vector(vector.fila)) %*% ginv(diag(as.vector(vector.fila1)))
    X1 <- R1 %*% matriz
    vector.columna1 <- colSums(X1)
    S1 <- diag(as.vector(vector.columna)) * (diag(as.vector(1/vector.columna1)))
    S1[is.nan(S1)] <- 0L
    S1[is.infinite(S1)] <- 1L
    #   S1 <-  diag(as.vector(vector.columna)) * ginv(diag(as.vector(vector.columna1)))
    X2 <- X1 %*% S1
    dif <- max((abs(X2 - matriz)))
    iter <- iter + 1
  }
  X2 <- X2*(vector.fila/rowSums(X2))
  X2[is.nan(X2)] <- 0L
  X2[is.infinite(X2)] <- 1L
  X2 <- t(t(X2)*(vector.columna/colSums(X2)))
  X2[is.nan(X2)] <- 0L
  X2[is.infinite(X2)] <- 1L

  return(X2)
}

# ------ Bootstrap confidence intervals ------------
# Bootstrap confidence intervals via KKT perturbation
#'
.bootstrap_ci <- function(P.gme, Sigma, X0, Y0, B, m.bound,
                          ipf, ipf.tol, ipf.max.iter, lb, ub,
                          opts, confidence, lambda) {

  R <- ncol(X0)
  C <- ncol(Y0)
  n <- nrow(X0)
  n.p    <- R * C
  alpha  <- 1 - confidence

  # Cholesky of Sigma for efficient multivariate normal sampling.
  # If Sigma is not positive definite (near-singular), fall back to
  # diagonal (independent cells).
  L <- tryCatch(chol(Sigma),
    error = function(e) {
      warning("KKT covariance matrix is not positive definite; ",
        "bootstrap sampling uses diagonal approximation (independent cells).",
        call. = FALSE
      )
      diag(sqrt(pmax(diag(Sigma), 0)))
    }
  )

  # Storage: one row per replication, one column per cell of P (R*C)
  P.boot <- matrix(NA_real_, nrow = B, ncol = n.p)

  for (b in seq_len(B)) {

    # --- 1. Sample a perturbed global matrix ---
    # p.b ~ N(vec(P_gme), Sigma)  via Cholesky:  p.b = vec(P_gme) + L' * z
    z   <- stats::rnorm(n.p)
    p.b <- as.vector(P.gme) + crossprod(L, z)

    # Enforce structural zeros and non-negativity
    p.b[p.b < 1e-8] <- 1e-8
    p.b[as.vector(P.gme) == 0] <- 0
    # Project onto probability simplex row by row (Markov constraint)
    P.b <- matrix(p.b, nrow = R, ncol = C)
    P.b <- P.b/rowSums(P.b)
    # If a row sums to zero (all cells were zeroed), distribute uniformly
    P.b[is.nan(P.b)] <- 1/C
    P.b[P.gme == 0] <- 0
    P.b <- P.b/rowSums(P.b)

    # --- 2. IPF on the perturbed global matrix (if requested) ---
    if (ipf) {
      P.b <- .ipf(P.b, colSums(X0), colSums(Y0),
                         max.iter = ipf.max.iter, tol = ipf.tol)
    }
    P.b <- P.b/rowSums(P.b)
    P.b[is.nan(P.b)] <- 1/C
    P.b[P.b < 1e-8] <- 1e-8
    P.b[P.gme == 0] <- 0

    P.b <- list("P" = P.b, "lb" = lb, "ub" = ub)

    # --- 3. Local estimation with shrinkage toward P.b ---
    P.local.b <- .fit_local_all(
        X        = X0/rowSums(X0),
        Y        = Y0/rowSums(Y0),
        global.result = P.b,
        m.bound       = m.bound,
        lambda        = lambda,
        n = n, R = R, C = C,
        opts     = opts
    )

    # --- 4. IPF on each local matrix (if requested) ---
    if (ipf) {
      for (ii in seq_len(n)){
        P.local.b[[ii]] <- .ipf(P.local.b[[ii]], X0[ii, ], Y0[ii, ],
                              tol = ipf.tol, max.iter = ipf.max.iter)
      }
    }

    # --- 5. Compose local solutions into a final global matrix ---
    # Convert to counts, sum, and row-standardise (consistent with ei_it)
    P.b <- Reduce("+", lapply(seq_len(n), function(i)
      P.local.b[[i]] * X0[i, ]))   # proporciones * conteos de fila = counts
    P.b <- P.b / rowSums(P.b)      # row-estandarizar
    P.b[is.nan(P.b)] <- 1 / C
    P.boot[b, ] <- P.b
  }

  # --- 6. Empirical quantiles and standard error ---
  lo <- matrix(apply(P.boot, 2, stats::quantile, probs = alpha / 2),
               nrow = R, ncol = C)
  hi <- matrix(apply(P.boot, 2, stats::quantile, probs = 1 - alpha / 2),
               nrow = R, ncol = C)

  list(lo = lo, hi = hi)
}

#--- deterministic bounds -----------------------------------------
.bounds_compound <- function(origin, destination, scenario, J0, K0){
  origin <- as.matrix(origin)
  destination <- as.matrix(destination)
  I <- nrow(origin)
  J <- ncol(origin)
  K <- ncol(destination)
  lower <- upper <- matrix(0, J, K)
  lower.u <- upper.u <- array(NA, dim = c(J, K, I))
  for (i in 1L:I){
    limits <- .bounds(marg.row = origin[i, ], marg.col = destination[i, ])
    lower <- lower + limits$lower*origin[i, ]
    upper <- upper + limits$upper*origin[i, ]
    lower.u[, , i] <- limits$lower
    upper.u[, , i] <- limits$upper
  }
  lower <- lower*(colSums(origin)^-1L)
  upper <- upper*(colSums(origin)^-1L)

  m.l <- .constraints_scenario_bounds(lower, lower.u, scenario, J0, K0)
  m.u <- .constraints_scenario_bounds(upper, upper.u, scenario, J0, K0)
  lower <- m.l$m.global
  lower.u <- m.l$m.units
  upper <- m.u$m.global
  upper.u <- m.u$m.units

  rownames(lower) <- rownames(upper) <- colnames(origin)
  colnames(lower) <- colnames(upper) <- colnames(destination)
  dimnames(lower.u) <- dimnames(upper.u) <- c(dimnames(lower),
                                              list(rownames(origin)))

  return(list("lower" = lower, "upper" = upper,
              "lower.units" = lower.u, "upper.units" = upper.u))
}

.constraints_scenario_bounds <- function(m.global, m.units, scenario, J0, K0){
  J <- nrow(m.global)
  K <- ncol(m.global)
  if((scenario == "raw" & J > J0 & K > K0) |
     (scenario == "regular" & J == J0 & K > K0) |
     (scenario == "ordinary" & J > J0 & K == K0) |
     (scenario == "enriched" & J == J0 & K == K0) |
     (scenario == "semifull")) {
    m.global[J, K] <- 0L
    m.units[J, K, ] <- 0L
  } else if ((scenario == "regular" & J > J0 & K > K0) |
             (scenario == "enriched" & J > J0 & K == K0) |
             (scenario == "full")) {
    m.global[J, K] <- 0L
    m.units[J, K, ] <- 0L
    m.global[J - 1L, K] <- 0L
    m.units[J - 1L, K, ] <- 0L
  } else if ((scenario == "ordinary" & J > J0 & K > K0) |
             (scenario == "enriched" & J == J0 & K > K0)) {
    m.global[J, K] <- 0L
    m.units[J, K, ] <- 0L
    m.global[J, K - 1L] <- 0L
    m.units[J, K - 1L, ] <- 0L
  } else if ((scenario == "enriched" & J > J0 & K > K0) |
             (scenario == "gold")) {
    m.global[J, K] <- 0L
    m.units[J, K, ] <- 0L
    m.global[J, K - 1L] <- 0L
    m.units[J, K - 1L, ] <- 0L
    m.global[J - 1L, K] <- 0L
    m.units[J - 1L, K, ] <- 0L
    m.global[J - 1L, K - 1L] <- 0L
    m.units[J - 1L, K - 1L, ] <- 0L
  }
  return(list("m.global" = m.global, "m.units" = m.units))
}

# Calcula los bounds correspondientes a la coordenada (1,1) de una tabla 2x2
# filas: vector de orden dos con los marginales por fila
# columnas: vector de orden dos con los marginales por fila
.bounds_uni <- function(filas, columnas){
  Xi <- filas[1L]/sum(filas)
  Ti <- columnas[1L]/sum(columnas)
  Li <- max(0L, (Ti - (1L- Xi))/Xi)
  Ui <- min(1L, Ti/Xi)
  if (Xi == 0) Li <- Ui <- 0
  return(list("lower" = Li, "upper" = Ui))
}

# Calcula los bounds correspondientes a todas las coordenadas de la matriz
.bounds <- function(marg.row, marg.col){
  J <- length(marg.row)
  K <- length(marg.col)
  lower <- upper <- matrix(NA, J, K)
  for (j in 1L:J){
    for (k in 1L:K){
      filas <- c(marg.row[j], sum(marg.row) - marg.row[j])
      columnas <- c(marg.col[k], sum(marg.col) - marg.col[k])
      limits <- .bounds_uni(filas = filas, columnas = columnas)
      lower[j, k] <- limits$lower
      upper[j, k] <- limits$upper
    }
  }
  rownames(lower) <- rownames(upper) <- names(marg.row)
  colnames(lower) <- colnames(upper) <- names(marg.col)
  return(list("lower" = lower, "upper" = upper))
}


