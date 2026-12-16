# Revision check for thesis draft v14. Run from the repository root.
suppressMessages({library(preprocessCore); library(pROC)})
S <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "16_REVISION_V14_CHECKS/TABLE"; source("16_REVISION_V14_CHECKS/SCRIPT/rev4_combat_functions_from_11_apply_holdout.R")
tr <- readRDS("data/processed/combined_train.rds"); ho <- readRDS("data/processed/internal_val_holdout.rds"); hp <- readRDS("data/processed/internal_val_holdout_processed.rds")
ml <- readRDS("data/processed/new/ml_features.rds")
genes <- rownames(tr$expr); tq <- tr$expr_qnorm[genes,]; tc <- tr$expr[genes,]; tm <- tr$meta; hm <- ho$meta; hpre <- ho$expr_prenorm[genes,]
mod_t <- mk_mod(tm); mod_h <- mk_mod(hm)
# A. reconstruction of the saved training ComBat matrix
par <- fit_combat(tq, tm$batch_full, mod_t); rec <- apply_combat(par, tq, tm$batch_full, mod_t)
cat("A. train reconstruction max|err| batch_full:", signif(max(abs(rec - tc)),3), "\n")
ps <- fit_combat(tq, tm$dataset, mod_t); cat("   study-level batch max|err|:", signif(max(abs(apply_combat(ps, tq, tm$dataset, mod_t) - tc)),3), "\n")
# B. reproduce the saved processed hold-out
target <- rowMeans(apply(tq, 2, sort)); hq <- normalize.quantiles.use.target(as.matrix(hpre), target); dimnames(hq) <- dimnames(hpre)
hc <- apply_combat(par, hq, hm$batch_full, mod_h); dimnames(hc) <- dimnames(hq)
cat("B. reproduced hold-out vs saved: max|diff|", signif(max(abs(hc - hp$expr[genes, colnames(hc)])),3), "\n")
# C. each hold-out sample is corrected independently of the other hold-out samples
set.seed(1); idx <- sort(sample(ncol(hpre), 20)); hq2 <- normalize.quantiles.use.target(as.matrix(hpre[, idx]), target)
hc2 <- apply_combat(par, hq2, hm$batch_full[idx], mod_h[idx, , drop = FALSE]); cat("C. 20-sample subset vs full run: max|diff|", signif(max(abs(hc2 - hc[, idx])),3), "\n")
cat("   delta.star summary (all genes, batches):", signif(quantile(par$delta.star, c(.05,.5,.95)),3), "\n")
# D. label-free variants of the covariate term
mk <- function(g) { m <- mod_h; m[, "groupRA"] <- g; m }
pRA <- mean(tm$group == "RA")
variants <- list(labels_used = hc, all_HC = apply_combat(par, hq, hm$batch_full, mk(0)), all_RA = apply_combat(par, hq, hm$batch_full, mk(1)), train_prevalence = apply_combat(par, hq, hm$batch_full, mk(pRA)))
cat("   training RA proportion:", round(pRA,3), "\n")
for (v in names(variants)[-1]) cat("   mean|diff| vs labels_used,", v, ":", signif(mean(abs(variants[[v]] - hc)),3), " max:", signif(max(abs(variants[[v]] - hc)),3), "\n")
z <- function(M) t(apply(M, 1, function(v) (v - mean(v)) / sd(v)))
for (sx in c("F","M")) { pg <- if (sx=="F") ml$female$consensus else ml$male$consensus
  ct <- which(tm$sex == sx); yt <- factor(tm$group[ct], levels = c("HC","RA")); Xt <- tc[pg, ct]; mu <- rowMeans(Xt); sg <- apply(Xt, 1, sd)
  Zt <- as.data.frame(t(z(Xt))); colnames(Zt) <- make.names(pg); fit <- suppressWarnings(glm(yt ~ ., data = cbind(yt = yt, Zt), family = binomial))
  chh <- which(hm$sex == sx); yh <- factor(hm$group[chh], levels = c("HC","RA"))
  cat(sprintf("D. %s panel: %s | hold-out n=%d (RA %d, HC %d)\n", sx, paste(pg, collapse=","), length(yh), sum(yh=="RA"), sum(yh=="HC")))
  for (v in names(variants)) { Xh <- variants[[v]][pg, chh]
    Zw <- as.data.frame(t(z(Xh))); colnames(Zw) <- make.names(pg)                 # within-hold-out z (as in the thesis)
    Zf <- as.data.frame(t((Xh - mu) / sg)); colnames(Zf) <- make.names(pg)        # training mean/SD (frozen)
    a <- function(Z) { r <- roc(yh, as.numeric(predict(fit, newdata = Z, type = "response")), direction = "<", levels = c("HC","RA"), quiet = TRUE); ci <- if (length(yh) < 20) { set.seed(1234); suppressWarnings(ci.auc(r, method="bootstrap", boot.n=2000)) } else ci.auc(r); sprintf("%.3f (%.3f-%.3f)", auc(r), ci[1], ci[3]) }
    cat(sprintf("   %-17s within-hold-out z: %s | training-scale z: %s\n", v, a(Zw), a(Zf))) }
  # per-gene AUC in label-free version
  for (g in pg) { r1 <- roc(yh, hc[g, chh], levels=c("HC","RA"), direction=">", quiet=TRUE); r2 <- roc(yh, variants$train_prevalence[g, chh], levels=c("HC","RA"), direction=">", quiet=TRUE); cat(sprintf("      %s per-gene AUC labels_used %.3f | label-free %.3f\n", g, auc(r1), auc(r2))) } }
