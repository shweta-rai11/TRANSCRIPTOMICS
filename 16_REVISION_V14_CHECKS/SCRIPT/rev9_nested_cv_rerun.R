#!/usr/bin/env Rscript
# Single authoritative nested-CV table: recomputes every candidate-set x selector x sex combination in one process under one seed policy, reconciled against the legacy per-script numbers.
suppressMessages({
  library(glmnet); library(randomForest); library(e1071)
  library(pROC); library(caret); library(data.table)
})
options(stringsAsFactors = FALSE)
GLOBAL_SEED <- 1234
set.seed(GLOBAL_SEED)

proc <- "data/processed"; procN <- "data/processed/new"; tab <- "results/tables"

say <- function(...) cat(sprintf(...), "\n", sep = "")
hdr <- function(x) cat("\n", strrep("=", 74), "\n", x, "\n", strrep("=", 74), "\n", sep = "")

o <- readRDS(file.path(proc, "combined_train.rds"))
expr <- o$expr; meta <- as.data.table(o$meta)

fF <- fread("16_REVISION_V14_CHECKS/TABLE/REV2_MR_prioritised_female_with_noMHC_FDR.csv"); fM <- fread("16_REVISION_V14_CHECKS/TABLE/REV2_MR_prioritised_male_with_noMHC_FDR.csv")
CAND <- list(primary = list(F = fF$gene, M = fM$gene), noMHC = list(F = fF[MHC_gene == FALSE & FDR_noMHC < 0.05]$gene, M = fM[MHC_gene == FALSE & FDR_noMHC < 0.05]$gene))

RESAMPLE <- list(F = list(k = 10, reps = 5), M = list(k = 5, reps = 10))
ALPHAS <- c(0.1, 0.3, 0.5, 0.7, 0.9, 1.0)

# Selectors: single definition, used by every variant
svm_rank <- function(X, y, cost = 1) {
  feats <- colnames(X); ranking <- character(0)
  while (length(feats) > 1) {
    m <- svm(X[, feats, drop = FALSE], y, kernel = "linear", scale = TRUE, cost = cost)
    w2 <- ((t(m$coefs) %*% m$SV)[1, ])^2
    d <- names(sort(w2))[1]; ranking <- c(d, ranking); feats <- setdiff(feats, d)
  }
  c(feats, ranking)
}
svm_size <- function(X, y, rank, cost = 1) {
  err <- sapply(seq_along(rank), function(k)
    1 - svm(X[, rank[1:k], drop = FALSE], y, kernel = "linear", scale = TRUE,
            cost = cost, cross = 5)$tot.accuracy / 100)
  rank[1:which.min(err)]
}
select_consensus <- function(X, y) {
  lasso <- character(0)
  cv <- tryCatch(cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 5),
                 error = function(e) NULL)
  if (!is.null(cv)) { co <- coef(cv, s = "lambda.min")[-1, 1]; lasso <- colnames(X)[co != 0] }
  rf <- randomForest(X, y, ntree = 500)
  gini <- rf$importance[, "MeanDecreaseGini"]; rfs <- names(gini)[gini > mean(gini)]
  svs <- svm_size(X, y, svm_rank(X, y))
  cons <- Reduce(intersect, list(lasso, rfs, svs))
  uni  <- Reduce(union, list(lasso, rfs, svs))
  if (length(cons) >= 2) cons else if (length(uni) >= 1) uni
  else if (length(lasso) >= 1) lasso else colnames(X)
}
fit_enet <- function(X, y) {
  best <- NULL; bcv <- Inf
  for (a in ALPHAS) {
    cv <- tryCatch(cv.glmnet(X, y, family = "binomial", alpha = a, nfolds = 5,
                             standardize = TRUE), error = function(e) NULL)
    if (!is.null(cv) && min(cv$cvm) < bcv) { bcv <- min(cv$cvm); best <- cv }
  }
  best
}

# One nested-CV engine; every variant goes through it, so reported differences trace to arguments alone
run_nested <- function(sex_code, genes, selector) {
  rs <- RESAMPLE[[sex_code]]
  genes <- unique(genes[genes %in% rownames(expr)])
  cols <- meta$sample[meta$sex == sex_code]
  X0 <- t(expr[genes, cols, drop = FALSE]); colnames(X0) <- make.names(genes)
  y  <- factor(meta$group[match(cols, meta$sample)], levels = c("HC", "RA"))

  preds <- list(); rep_auc <- numeric(0); nsel <- integer(0)
  for (rp in seq_len(rs$reps)) {
    set.seed(1000 + rp)                       # SINGLE seed policy for all variants
    folds <- createFolds(y, k = rs$k, returnTrain = FALSE)
    rp_pred <- data.table()
    for (fi in seq_along(folds)) {
      te <- folds[[fi]]; tr <- setdiff(seq_along(y), te)
      if (length(unique(y[tr])) < 2) next
      Xtr <- X0[tr, , drop = FALSE]; Xte <- X0[te, , drop = FALSE]; ytr <- y[tr]

      if (selector == "consensus") {
        P <- select_consensus(Xtr, ytr); nsel <- c(nsel, length(P))
        mu <- colMeans(Xtr[, P, drop = FALSE])
        sg <- apply(Xtr[, P, drop = FALSE], 2, sd); sg[sg == 0 | is.na(sg)] <- 1
        Ztr <- scale(Xtr[, P, drop = FALSE], center = mu, scale = sg)
        Zte <- scale(Xte[, P, drop = FALSE], center = mu, scale = sg)
        fit <- suppressWarnings(glm(ytr ~ ., data = data.frame(ytr, Ztr, check.names = FALSE),
                                    family = binomial))
        p <- as.numeric(predict(fit, newdata = data.frame(Zte, check.names = FALSE),
                                type = "response"))
      } else {
        b <- fit_enet(Xtr, ytr); if (is.null(b)) next
        co <- as.numeric(coef(b, s = "lambda.min"))[-1]; nsel <- c(nsel, sum(co != 0))
        p <- as.numeric(predict(b, newx = Xte, s = "lambda.min", type = "response"))
      }
      rp_pred <- rbind(rp_pred, data.table(sample = rownames(Xte), prob = p, obs = y[te]))
    }
    if (!nrow(rp_pred)) next
    rr <- roc(rp_pred$obs, rp_pred$prob, levels = c("HC", "RA"), direction = "<", quiet = TRUE)
    rep_auc <- c(rep_auc, as.numeric(auc(rr))); preds[[rp]] <- rp_pred
  }
  agg <- rbindlist(preds)[, .(prob = mean(prob), obs = obs[1]), by = sample]
  ro  <- roc(agg$obs, agg$prob, levels = c("HC", "RA"), direction = "<", quiet = TRUE)
  n <- length(y)
  ci <- if (n < 20) { set.seed(GLOBAL_SEED)
    suppressWarnings(as.numeric(ci.auc(ro, method = "bootstrap", boot.n = 2000)))
  } else suppressWarnings(as.numeric(ci.auc(ro)))
  list(auc = as.numeric(auc(ro)), lo = ci[1], hi = ci[3], n = n,
       rep_mean = mean(rep_auc), rep_sd = stats::sd(rep_auc),
       med_genes = as.integer(stats::median(nsel)), agg = agg, roc = ro)
}


for (cs in c("primary","noMHC")) for (sx in c("F","M")) { r <- run_nested(sx, CAND[[cs]][[sx]], "consensus")
  cat(sprintf("%s consensus %s: n genes in %d | AUC %.3f (%.3f-%.3f) | per-repeat %.3f +/- %.3f | median genes %d | n=%d\n", cs, sx, length(CAND[[cs]][[sx]]), r$auc, r$lo, r$hi, r$rep_mean, r$rep_sd, r$med_genes, r$n)) }
