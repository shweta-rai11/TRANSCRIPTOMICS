# Revision 7 sensitivity analyses for the sex-stratified DEG lists (same model as 02_DIFFERENTIAL_GENE_EXPRESSION/SCRIPT/01_dge.R)
suppressMessages({library(limma); library(data.table)})
S <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "16_REVISION_V14_CHECKS/TABLE"; set.seed(1234)
o <- readRDS("data/processed/combined_train.rds"); expr <- o$expr; qn <- o$expr_qnorm; meta <- o$meta
meta$group <- factor(meta$group, levels = c("HC","RA")); meta$batch_full <- factor(meta$batch_full); meta$dataset <- factor(meta$dataset)
pc <- fread("13_IMMUNE_DECONVOLUTION/TABLE/CELL_composition_pca.csv"); cat("composition PCA rows:", nrow(pc), "| all training samples present:", all(meta$sample %in% pc$sample), "\n")
meta <- cbind(meta, as.data.frame(pc[match(meta$sample, pc$sample), .(cPC1 = PC1, cPC2 = PC2, cPC3 = PC3)]))
fitde <- function(E, md, form) { d <- model.matrix(form, md); q <- qr(d); if (q$rank < ncol(d)) d <- d[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  aw <- arrayWeights(E, d); f <- lmFit(E, d, weights = aw); list(fit = f, tt = topTable(eBayes(f), coef = "groupRA", number = Inf, sort.by = "none")) }
sets <- list(All = meta$sample, Female = meta$sample[meta$sex == "F"], Male = meta$sample[meta$sex == "M"])
prim <- lapply(sets, function(cols) fitde(expr[, cols], meta[match(cols, meta$sample), ], ~ group))
# (a) thresholds, (b) treat
thr <- c(0, 0.1, 0.2, 0.3, log2(1.5))
A <- rbindlist(lapply(names(prim), function(nm) { tt <- prim[[nm]]$tt
  data.table(comparison = nm, lfc = round(thr, 3), n_FDR05_and_absLFC_gt = sapply(thr, function(L) sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > L)),
             treat_n = sapply(thr, function(L) if (L == 0) NA_integer_ else sum(topTreat(treat(prim[[nm]]$fit, lfc = L), coef = "groupRA", number = Inf)$adj.P.Val < 0.05)),
             median_absLFC_sig = sapply(thr, function(L) round(median(abs(tt$logFC[tt$adj.P.Val < 0.05 & abs(tt$logFC) > L])), 3))) }))
cat("\n(a,b) THRESHOLDS AND TREAT\n"); print(A); fwrite(A, file.path(S, "rev7_thresholds.csv"))
# (c) covariate models
sig <- function(tt) rownames(tt)[tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.1]
C <- rbindlist(lapply(c("Female", "Male"), function(nm) { cols <- sets[[nm]]; md <- droplevels(meta[match(cols, meta$sample), ]); p <- sig(prim[[nm]]$tt)
  mods <- list("ComBat matrix, ~ group (primary)" = list(expr, ~ group), "ComBat matrix, ~ group + study" = list(expr, ~ group + dataset),
               "ComBat matrix, ~ group + 3 cell-composition PCs" = list(expr, ~ group + cPC1 + cPC2 + cPC3), "ComBat matrix, ~ group + study + 3 cell-composition PCs" = list(expr, ~ group + dataset + cPC1 + cPC2 + cPC3),
               "pre-ComBat matrix, ~ group + batch" = list(qn, ~ group + batch_full), "pre-ComBat matrix, ~ group + batch + 3 cell-composition PCs" = list(qn, ~ group + batch_full + cPC1 + cPC2 + cPC3))
  rbindlist(lapply(names(mods), function(m) { tt <- fitde(mods[[m]][[1]][, cols], md, mods[[m]][[2]])$tt; s <- sig(tt)
    data.table(sex = nm, model = m, n_DEG = length(s), shared_with_primary = length(intersect(s, p)), pct_of_primary_retained = round(100 * length(intersect(s, p)) / length(p), 1), median_absLFC = round(median(abs(tt[s, "logFC"])), 3)) })) }))
cat("\n(c) COVARIATE MODELS\n"); print(C); fwrite(C, file.path(S, "rev7_covariates.csv"))
# (d) male vs female statistics
tf <- prim$Female$tt; tm <- prim$Male$tt
cat(sprintf("\n(d) male vs female across %d genes: t Pearson %.3f, Spearman %.3f | logFC Pearson %.3f, Spearman %.3f\n", nrow(tf), cor(tf$t, tm$t), cor(tf$t, tm$t, method = "spearman"), cor(tf$logFC, tm$logFC), cor(tf$logFC, tm$logFC, method = "spearman")))
cat(sprintf("    slope of male logFC on female logFC: %.3f | median |logFC| all genes F %.3f M %.3f | residual SD (sigma) median F %.3f M %.3f\n", coef(lm(tm$logFC ~ tf$logFC))[2], median(abs(tf$logFC)), median(abs(tm$logFC)), median(prim$Female$fit$sigma), median(prim$Male$fit$sigma)))
# (e) female subsamples of 38 (17 RA, 21 HC)
fRA <- meta$sample[meta$sex == "F" & meta$group == "RA"]; fHC <- meta$sample[meta$sex == "F" & meta$group == "HC"]; B <- 200
sub <- rbindlist(lapply(seq_len(B), function(b) { cols <- c(sample(fRA, 17), sample(fHC, 21)); tt <- fitde(expr[, cols], meta[match(cols, meta$sample), ], ~ group)$tt; s <- tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.1
  data.table(b = b, n_DEG = sum(s), median_absLFC_sig = if (any(s)) median(abs(tt$logFC[s])) else NA_real_, cor_t_with_full_female = cor(tt$t, tf$t), cor_t_with_male = cor(tt$t, tm$t)) }))
fwrite(sub, file.path(S, "rev7_female_subsamples.csv"))
cat(sprintf("\n(e) %d female subsamples of 38 (17 RA, 21 HC): n DEG median %.0f (IQR %.0f-%.0f; range %d-%d) | median |logFC| of significant genes: median %.3f (IQR %.3f-%.3f)\n", B, median(sub$n_DEG), quantile(sub$n_DEG, .25), quantile(sub$n_DEG, .75), min(sub$n_DEG), max(sub$n_DEG), median(sub$median_absLFC_sig, na.rm = TRUE), quantile(sub$median_absLFC_sig, .25, na.rm = TRUE), quantile(sub$median_absLFC_sig, .75, na.rm = TRUE)))
cat(sprintf("    subsamples with more DEGs than the male stratum (5820): %d of %d | 2.5th-97.5th percentile of n DEG: %.0f-%.0f | subsamples with zero DEGs: %d\n", sum(sub$n_DEG > sum(tm$adj.P.Val < 0.05 & abs(tm$logFC) > 0.1)), B, quantile(sub$n_DEG, .025), quantile(sub$n_DEG, .975), sum(sub$n_DEG == 0)))
cat(sprintf("    male observed: n DEG %d, median |logFC| %.3f | female full: n DEG %d, median |logFC| %.3f\n", sum(tm$adj.P.Val < 0.05 & abs(tm$logFC) > 0.1), median(abs(tm$logFC[tm$adj.P.Val < 0.05 & abs(tm$logFC) > 0.1])), sum(tf$adj.P.Val < 0.05 & abs(tf$logFC) > 0.1), median(abs(tf$logFC[tf$adj.P.Val < 0.05 & abs(tf$logFC) > 0.1]))))
cat("    study composition: "); print(table(meta$sex, meta$dataset, meta$group))
