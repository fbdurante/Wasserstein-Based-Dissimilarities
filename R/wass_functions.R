# =============================================================================
# Wasserstein-based dissimilarities
#
# Functions accompanying:
#   A. Benevento, R. Castrovilli, F. Durante, D. Gallo, G. Salvadori (2026).
#   Clustering climatological data using the Wasserstein distance:
#   from univariate to compound events. Journal of Big Data.
#   https://doi.org/10.1186/s40537-026-01558-7
#
# Required packages (called with `pkg::`): evir, transport, copula
# =============================================================================


# -----------------------------------------------------------------------------
# Closed form of  int_0^1 |t log(t)|^p dt = Gamma(p + 1) / (p + 1)^(p + 1)
# (Remark 1 in the paper). It equals 1/4 for p = 1 and 2/27 for p = 2.
# -----------------------------------------------------------------------------
int.tlogt <- function(p) gamma(p + 1) / (p + 1)^(p + 1)


# =============================================================================
# 1) Marginal distribution dissimilarity  (Eqs. 2-3)
# =============================================================================

# 1a) p-Wasserstein distance between two samples, assuming GEV margins.
#     The GEV parameters are fitted inside the function.
Wass.GEV <- function(x1, x2, p = 2) {
  par1 <- evir::gev(x1)$par.ests
  par2 <- evir::gev(x2)$par.ests
  Wass.GEV.precomputed(par1, par2, p = p)
}

# Same distance, from already-fitted GEV parameters
# (named vectors with elements "xi", "sigma", "mu"), by numerical integration.
Wass.GEV.precomputed <- function(par1, par2, p = 2) {
  Q1 <- function(t) evir::qgev(t, xi = par1["xi"], sigma = par1["sigma"], mu = par1["mu"])
  Q2 <- function(t) evir::qgev(t, xi = par2["xi"], sigma = par2["sigma"], mu = par2["mu"])

  result <- tryCatch(
    integrate(function(t) abs(Q1(t) - Q2(t))^p, lower = 0.001, upper = 0.9999),
    error = function(e) list(value = NA)
  )
  result$value^(1 / p)
}

# Same distance, approximating the integral by a Riemann sum on n points of
# (0.001, 0.9999). This is the version used to build Delta.1a.
Wass.GEV.precomputed.sum <- function(par1, par2, p = 2, n = 1000) {
  Q1 <- function(t) evir::qgev(t, xi = par1["xi"], sigma = par1["sigma"], mu = par1["mu"])
  Q2 <- function(t) evir::qgev(t, xi = par2["xi"], sigma = par2["sigma"], mu = par2["mu"])

  t_seq <- seq(0.001, 0.9999, length.out = n)
  dt    <- diff(t_seq)[1]

  sum_val <- sum(abs(Q1(t_seq) - Q2(t_seq))^p) * dt
  sum_val^(1 / p)
}

# 1b) Empirical (nonparametric) p-Wasserstein distance between two samples.
Wass.Emp <- function(x1, x2, p = 2) {
  transport::wasserstein1d(x1, x2, p)
}


# =============================================================================
# 2) Copula-based dissimilarity  (Eqs. 4-6)
#    The distance between copulas is computed through their Kendall
#    distribution functions.
# =============================================================================

# 2a) Parametric version for bivariate Extreme-Value copulas:
#     K_C(t) = t - (1 - tau) t log(t), so that
#     d_Wp(K_C1, K_C2)^p = |tau1 - tau2|^p * int_0^1 |t log t|^p dt.
#     (x1, y1) are the two attributes at the first site,
#     (x2, y2) the two attributes at the second site.
Wass.Kendall.EV <- function(x1, y1, x2, y2, p = 2) {
  tau.1 <- cor(x1, y1, method = "kendall")
  tau.2 <- cor(x2, y2, method = "kendall")
  Wass.Kendall.EV.fast(tau.1, tau.2, p = p)
}

# Same distance from precomputed Kendall's taus (vectorised in tau.1, tau.2).
Wass.Kendall.EV.fast <- function(tau.1, tau.2, p = 2) {
  (abs(tau.1 - tau.2)^p * int.tlogt(p))^(1 / p)
}

# 2b) Nonparametric version, based on the empirical Kendall distribution.
#     Returns the empirical Kendall d.f. on a grid and an approximation of its
#     inverse.
Kendall.inv.approx <- function(U, t_grid = seq(0.01, 0.99, length.out = 200)) {
  K_vals <- sapply(t_grid, function(t) copula::Kn(t, U, method = "GNZ"))
  list(
    K    = K_vals,
    t    = t_grid,
    Kinv = approxfun(x = K_vals, y = t_grid, rule = 2, ties = mean)
  )
}

# L2 distance between two inverse Kendall functions evaluated on a grid
# (Kinv1, Kinv2 are the `$Kinv` elements returned by Kendall.inv.approx).
Wass.Kendall.Emp <- function(Kinv1, Kinv2,
                             grid_int = seq(0.01, 0.99, length.out = 500)) {
  sqrt(mean((Kinv1(grid_int) - Kinv2(grid_int))^2))
}


# =============================================================================
# 3) Pairwise comonotonicity  (Eqs. 7, 8, 15)
#    Distance between the copula of (X_i(s_l), X_i(s_l')) and the
#    comonotonicity copula M, for a fixed attribute i.
# =============================================================================

# 3a) Parametric version (EV copula):
#     delta^p = (1 - tau)^p * int_0^1 |t log t|^p dt.
Wass.M.EV <- function(x1, x2, p = 2) {
  Wass.M.EV.tau(cor(x1, x2, method = "kendall"), p = p)
}

# Same distance from a Kendall's tau (vectorised: `tau` may be a matrix of
# pairwise taus, e.g. cor(X, method = "kendall")).
Wass.M.EV.tau <- function(tau, p = 2) {
  (abs(1 - tau)^p * int.tlogt(p))^(1 / p)
}

# Wass.M.EV for all pairs of columns of X (n observations x L sites).
# Returns the L x L dissimilarity matrix (zero diagonal).
Wass.M.EV.matrix <- function(X, p = 2) {
  tau <- cor(as.matrix(X), method = "kendall")
  D <- unname(Wass.M.EV.tau(tau, p = p))
  diag(D) <- 0
  D
}

# 3b) Nonparametric version, using the empirical Kendall distribution
#     (K_M(t) = t for the comonotonicity copula, Eq. 8).
Wass.M.Emp <- function(x1, x2, p = 2) {
  K.inv  <- Kendall.inv.approx(cbind(x1, x2))$Kinv
  result <- integrate(function(t) abs(K.inv(t) - t)^p, lower = 0, upper = 1)
  result$value^(1 / p)
}

# Same distance, approximating the integral with a mean over n.points.
Wass.M.Emp.fast <- function(x1, x2, p = 2, n.points = 100) {
  K.inv  <- Kendall.inv.approx(cbind(x1, x2))$Kinv
  t_vals <- seq(0, 1, length.out = n.points)
  mean(abs(K.inv(t_vals) - t_vals)^p)^(1 / p)
}

# 3c) Exact version of the empirical distance.
#     The empirical Kendall d.f. of (x1, x2) is the d.f. of the Kendall
#     pseudo-observations
#        W_k = #{j : x1_j < x1_k, x2_j < x2_k} / (n + 1),   k = 1..n
#     (the "GNZ" estimator of copula::Kn). Its inverse is the step function
#     equal to the k-th smallest W on ((k-1)/n, k/n], and K_M^{-1}(u) = u, so
#        d^p = sum_k int_{(k-1)/n}^{k/n} |W_(k) - u|^p du,
#     which is computed in closed form (no grid, no interpolation).

# int_a^b |w - u|^p du = G(b - w) - G(a - w), with G(x) = sign(x)|x|^(p+1)/(p+1)
.int.abs.pow <- function(w, a, b, p) {
  G <- function(x) sign(x) * abs(x)^(p + 1) / (p + 1)
  G(b - w) - G(a - w)
}

Kendall.pseudo.obs <- function(x1, x2) {
  n <- length(x1)
  colSums(outer(x1, x1, "<") & outer(x2, x2, "<")) / (n + 1)
}

Wass.M.Emp.exact <- function(x1, x2, p = 2) {
  W <- sort(Kendall.pseudo.obs(x1, x2))
  n <- length(W)
  k <- seq_len(n)
  sum(.int.abs.pow(W, (k - 1) / n, k / n, p))^(1 / p)
}

# Wass.M.Emp.exact for all pairs of columns of X (n observations x L sites),
# vectorised. Returns the L x L dissimilarity matrix (zero diagonal).
# Sites are processed in blocks of `block` to limit memory use.
Wass.M.Emp.matrix <- function(X, p = 2, block = 50) {
  X <- as.matrix(X)
  n <- nrow(X); L <- ncol(X)
  # A[j, k, l] = 1 if X[j, l] < X[k, l]
  A <- array(0, c(n, n, L))
  for (l in seq_len(L)) A[, , l] <- outer(X[, l], X[, l], "<")
  # B[[k]] is n x L: column l holds A[, k, l]
  B <- lapply(seq_len(n), function(k) A[, k, ])
  rm(A)

  a <- (seq_len(n) - 1) / n
  b <- seq_len(n) / n
  D <- matrix(0, L, L)
  for (start in seq(1, L, by = block)) {
    rows <- start:min(start + block - 1, L)
    # W[k, (r, l)] = #{j : X_j,r < X_k,r and X_j,l < X_k,l}, for r in rows, all l
    W <- t(sapply(B, function(Bk) as.vector(crossprod(Bk[, rows, drop = FALSE], Bk)))) / (n + 1)
    # sort each column (each pair of sites)
    W <- matrix(W[order(col(W), W)], nrow = n)
    D[rows, ] <- matrix(colSums(.int.abs.pow(W, a, b, p))^(1 / p), nrow = length(rows))
  }
  diag(D) <- 0
  D
}


# =============================================================================
# 4) Multivariate comonotonicity  (aggregation of the pairwise
#    comonotonicity dissimilarities of the single attributes)
#
#    delta_{l,l'} = max_i  d_Wp( M , C_{X_i(s_l), X_i(s_l')} ) / c_i,
#    c_i = max_{k,k'} d_Wp( M , C_{X_i(s_k), X_i(s_k')} )
#
#    Delta11, Delta12 are the pairwise-comonotonicity matrices of method 3
#    for the two attributes (here Delta.3a for temperature and Delta.3b for
#    soil moisture). Each matrix is first divided by its largest entry, so
#    that both lie in [0, 1] and neither attribute dominates the aggregation
#    only because its dissimilarities are larger in magnitude. Dividing by a
#    positive constant keeps the zero: delta_{l,l'} = 0 if and only if every
#    attribute is comonotone across the two sites.
#    type = "max" (used in the paper), "ave" or "min".
#    (`p` is unused and kept only for compatibility with earlier code.)
# =============================================================================
Wass.Multi.Cop <- function(Delta11, Delta12, p = 2, type = "max") {
  if (!all(dim(Delta11) == dim(Delta12))) {
    stop("Matrices Delta11 and Delta12 must have the same dimensions.")
  }
  if (max(Delta11) <= 0 || max(Delta12) <= 0) {
    stop("Each matrix must have at least one positive entry.")
  }
  type <- match.arg(type, choices = c("max", "min", "ave"))

  # normalization: each matrix divided by its maximum
  D1 <- Delta11 / max(Delta11)
  D2 <- Delta12 / max(Delta12)

  switch(type,
         max = pmax(D1, D2),
         min = pmin(D1, D2),
         ave = (D1 + D2) / 2)
}
