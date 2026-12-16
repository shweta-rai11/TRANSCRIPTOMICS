# Revision 8/10: AUC (95% CI) of the five saved classifiers in every validation set, plus cohort counts by sex.
suppressMessages({library(Biobase); library(pROC); library(caret); library(data.table); library(randomForest); library(kernlab); library(nnet)})
S <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "16_REVISION_V14_CHECKS/TABLE"; GLOBAL_SEED <- 1234
m <- readRDS("data/processed/new/ml_algo_models.rds")
o <- readRDS("data/processed/combined_train.rds"); h <- readRDS("data/processed/internal_val_holdout_processed.rds"); v <- readRDS("data/processed/new/val_synovium.rds")
e <- readRDS("data/raw/GSE15573_raw.rds"); if (is.list(e)) e <- e[[1]]
x <- exprs(e); if (max(x, na.rm = TRUE) > 50) x <- log2(x + 1); sym <- fData(e)[["Gene symbol"]]; keep <- !is.na(sym) & sym != ""; x <- x[keep, ]; sym <- sym[keep]
rmean <- rowMeans(x); best <- tapply(seq_along(sym), sym, function(ix) ix[which.max(rmean[ix])]); xg <- x[unlist(best), ]; rownames(xg) <- names(best); p <- pData(e)
ds <- list(
  "Internal hold-out" = list(expr = h$expr, y = factor(h$meta$group, levels = c("HC","RA")), sex = h$meta$sex),
  "External blood (GSE15573)" = list(expr = xg, y = factor(ifelse(grepl("Rheumatoid|RA", p[["status:ch1"]], ignore.case = TRUE), "RA", "HC"), levels = c("HC","RA")), sex = ifelse(grepl("Female", p[["gender:ch1"]], ignore.case = TRUE), "F", "M")),
  "Synovium (GSE89408)" = list(expr = v$logcpm, y = factor(ifelse(v$grp == "RA", "RA", "HC"), levels = c("HC","RA")), sex = v$sex))
zs <- function(M) t(apply(M, 1, function(u) { s <- sd(u); if (is.na(s) || s == 0) rep(0, length(u)) else (u - mean(u)) / s }))
auc_ci <- function(r) { n <- length(r$cases) + length(r$controls)
  ci <- if (n < 20) { set.seed(GLOBAL_SEED); suppressWarnings(as.numeric(ci.auc(r, method = "bootstrap", boot.n = 2000))) } else suppressWarnings(as.numeric(ci.auc(r)))
  c(auc = as.numeric(auc(r)), lo = ci[1], hi = ci[3], n = n) }
lab <- c(logreg = "Logistic regression", svm = "Support vector machine", knn = "k-nearest neighbours", rf = "Random forest", ann = "Neural network")
out <- list()
for (sx in c("female","male")) { code <- if (sx == "female") "F" else "M"; M <- m[[sx]]
  for (a in names(M$models)) { mo <- M$models[[a]]
    r <- mo$oof; ci <- auc_ci(r); out[[length(out)+1]] <- data.table(sex = sx, classifier = lab[[a]], dataset = "Training, cross-validated (5-fold x 5 repeats)", n_RA = sum(M$y == "RA"), n_HC = sum(M$y == "HC"), AUC = ci[1], lo = ci[2], hi = ci[3], n_roc = ci[4], missing = "")
    # apparent AUC on training
    ct <- which(o$meta$sex == code); Zt <- as.data.frame(t(zs(o$expr[M$genes, ct]))); colnames(Zt) <- M$colnames
    pa <- predict(mo$model, newdata = Zt, type = "prob")[, "RA"]; ra <- roc(factor(o$meta$group[ct], levels = c("HC","RA")), pa, direction = "<", levels = c("HC","RA"), quiet = TRUE); ci <- auc_ci(ra)
    out[[length(out)+1]] <- data.table(sex = sx, classifier = lab[[a]], dataset = "Training, apparent", n_RA = sum(M$y == "RA"), n_HC = sum(M$y == "HC"), AUC = ci[1], lo = ci[2], hi = ci[3], n_roc = ci[4], missing = "")
    for (dn in names(ds)) { d <- ds[[dn]]; cols <- which(d$sex == code); present <- M$genes[M$genes %in% rownames(d$expr)]
      Z <- as.data.frame(t(zs(d$expr[present, cols, drop = FALSE]))); colnames(Z) <- M$colnames[match(present, M$genes)]; for (g in setdiff(M$colnames, colnames(Z))) Z[[g]] <- 0; Z <- Z[, M$colnames, drop = FALSE]
      pr <- predict(mo$model, newdata = Z, type = "prob")[, "RA"]; r <- roc(d$y[cols], pr, direction = "<", levels = c("HC","RA"), quiet = TRUE); ci <- auc_ci(r)
      out[[length(out)+1]] <- data.table(sex = sx, classifier = lab[[a]], dataset = dn, n_RA = sum(d$y[cols] == "RA"), n_HC = sum(d$y[cols] == "HC"), AUC = ci[1], lo = ci[2], hi = ci[3], n_roc = ci[4], missing = paste(setdiff(M$genes, present), collapse = ";")) } } }
res <- rbindlist(out); res[, c("AUC","lo","hi") := lapply(.SD, round, 3), .SDcols = c("AUC","lo","hi")]
fwrite(res, file.path(S, "rev8_five_classifiers_auc.csv")); options(width = 200); print(res[, .(sex, classifier, dataset = substr(dataset, 1, 26), n_RA, n_HC, AUC, lo, hi, n_roc, missing)], nrows = 200)
cat("resampling of caret models:", m$female$models$logreg$model$control$method, m$female$models$logreg$model$control$number, "x", m$female$models$logreg$model$control$repeats, "\n")
