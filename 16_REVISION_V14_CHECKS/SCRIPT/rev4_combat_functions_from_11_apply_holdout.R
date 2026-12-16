# Revision check for thesis draft v14. Run from the repository root.
aprior <- function(d) { m <- mean(d); s2 <- var(d); (2 * s2 + m^2) / s2 }
bprior <- function(d) { m <- mean(d); s2 <- var(d); (m * s2 + m^3) / s2 }
postmean <- function(g.hat, g.bar, n, d.star, t2) (t2 * n * g.hat + d.star * g.bar) / (t2 * n + d.star)
postvar  <- function(sum2, n, a, b) (0.5 * sum2 + b) / (n / 2 + a - 1)
it.sol <- function(sdat, g.hat, d.hat, g.bar, t2, a, b, conv = 1e-4) {
  n <- rowSums(!is.na(sdat)); g.old <- g.hat; d.old <- d.hat; change <- 1
  while (change > conv) {
    g.new <- postmean(g.hat, g.bar, n, d.old, t2)
    sum2  <- rowSums((sdat - g.new %*% t(rep(1, ncol(sdat))))^2, na.rm = TRUE)
    d.new <- postvar(sum2, n, a, b)
    change <- max(abs(g.new - g.old) / g.old, abs(d.new - d.old) / d.old, na.rm = TRUE)
    g.old <- g.new; d.old <- d.new
  }
  list(g.star = g.old, d.star = d.old)
}

# Fit standardisation + EB batch parameters on TRAINING data only.
fit_combat <- function(dat, batch, mod) {
  batch <- factor(batch)
  lev <- levels(batch)
  batches <- lapply(lev, function(b) which(batch == b))
  n.batch <- length(lev); n.batches <- sapply(batches, length); n.array <- sum(n.batches)
  batchmod <- model.matrix(~ -1 + batch)
  design <- cbind(batchmod, mod[, -1, drop = FALSE])                    # drop intercept of mod (batch dummies carry it)
  B.hat <- solve(crossprod(design), t(design) %*% t(dat))              # (params x genes)
  grand.mean <- as.vector(crossprod(n.batches / n.array, B.hat[1:n.batch, , drop = FALSE]))
  var.pooled <- as.vector(((dat - t(design %*% B.hat))^2) %*% rep(1 / n.array, n.array))
  cov.coef <- B.hat[(n.batch + 1):nrow(B.hat), , drop = FALSE]         # covariate (group/sex) coefficients
  # standardise
  stand.mean <- grand.mean + t(mod[, -1, drop = FALSE] %*% cov.coef)
  s.data <- (dat - stand.mean) / (sqrt(var.pooled) %*% t(rep(1, n.array)))
  # batch EB parameters
  gamma.hat <- t(sapply(batches, function(ix) rowMeans(s.data[, ix, drop = FALSE])))
  delta.hat <- t(sapply(batches, function(ix) apply(s.data[, ix, drop = FALSE], 1, var)))
  gamma.bar <- rowMeans(gamma.hat); t2 <- apply(gamma.hat, 1, var)
  a.prior <- apply(delta.hat, 1, aprior); b.prior <- apply(delta.hat, 1, bprior)
  gamma.star <- delta.star <- matrix(NA, n.batch, nrow(dat))
  for (i in 1:n.batch) {
    tmp <- it.sol(s.data[, batches[[i]], drop = FALSE], gamma.hat[i, ], delta.hat[i, ],
                  gamma.bar[i], t2[i], a.prior[i], b.prior[i])
    gamma.star[i, ] <- tmp$g.star; delta.star[i, ] <- tmp$d.star
  }
  list(levels = lev, grand.mean = grand.mean, var.pooled = var.pooled,
       cov.coef = cov.coef, gamma.star = gamma.star, delta.star = delta.star)
}

# Apply FROZEN training parameters to new samples (holdout).
apply_combat <- function(par, dat, batch, mod) {
  batch <- as.character(batch)
  if (!all(batch %in% par$levels))
    stop("Holdout contains batch(es) absent from training: ",
         paste(setdiff(unique(batch), par$levels), collapse = ", "),
         " -> cannot freeze batch parameters for them.")
  stand.mean <- par$grand.mean + t(mod[, -1, drop = FALSE] %*% par$cov.coef)
  s.data <- (dat - stand.mean) / (sqrt(par$var.pooled) %*% t(rep(1, ncol(dat))))
  out <- s.data
  for (j in seq_len(ncol(dat))) {
    bi <- match(batch[j], par$levels)
    out[, j] <- (s.data[, j] - par$gamma.star[bi, ]) / sqrt(par$delta.star[bi, ])
  }
  out * (sqrt(par$var.pooled) %*% t(rep(1, ncol(dat)))) + stand.mean
}

# Build model matrices consistently for train and holdout (protect group + sex).
mk_mod <- function(m) {
  m$group <- factor(m$group, levels = c("HC", "RA"))
  m$sex   <- factor(m$sex,   levels = c("F", "M"))
  model.matrix(~ group + sex, data = m)
}
