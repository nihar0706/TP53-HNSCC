library(glmnet); library(pROC)
d <- readRDS("p1_data.rds"); x <- d$x; meta <- d$meta
stopifnot(identical(rownames(x), meta$sampleId))
table(meta$tp53_group)

# ============ A. p53 activity score by mutation class ============
p53_targets <- c("CDKN1A","MDM2","BAX","BBC3","PMAIP1","FAS","TP53I3","GADD45A",
                 "SESN1","SESN2","RRM2B","ZMAT3","RPS27L","TNFRSF10B","FDXR","DDB2",
                 "XPC","TIGAR","CCNG1","SPATA18","AEN","PLK3","TP53INP1","BTG2",
                 "SFN","EDA2R","TRIAP1","PHLDA3","DRAM1","APAF1","PERP","SERPINB5",
                 "POLH","SULF2")
tg <- intersect(p53_targets, colnames(x))
meta$p53_score <- rowMeans(scale(x[, tg]))   # average z-score across targets

grp <- factor(meta$tp53_group,
              levels = c("wild_type", "missense_hotspot", "missense_other", "truncating"),
              labels = c("WT", "Hotspot", "Other missense", "Truncating"))
k <- !is.na(grp)                              # drops "multiple" and "other"
boxplot(meta$p53_score[k] ~ droplevels(grp[k]),
        ylab = "p53 activity score", xlab = "",
        main = "p53 target activity by TP53 mutation class")
print(tapply(meta$p53_score[k], droplevels(grp[k]), median))
print(kruskal.test(meta$p53_score[k] ~ droplevels(grp[k])))
print(pairwise.wilcox.test(meta$p53_score[k], droplevels(grp[k]),
                           p.adjust.method = "BH"))

# ============ B. Can ML tell missense from truncating? ============
run_repeats2 <- function(xmat, lab, n_rep = 30) {
  aucs <- numeric(n_rep); picked <- list()
  for (r in 1:n_rep) {
    set.seed(r)
    test_idx <- unlist(lapply(levels(lab), function(cl) {
      i <- which(lab == cl); sample(i, round(0.25 * length(i)))
    }))
    x_tr <- xmat[-test_idx, ]; y_tr <- lab[-test_idx]
    x_te <- xmat[ test_idx, ]; y_te <- lab[ test_idx]
    foldid <- integer(length(y_tr))
    for (cl in levels(y_tr)) {
      i <- which(y_tr == cl)
      foldid[i] <- sample(rep(1:10, length.out = length(i)))
    }
    fit <- cv.glmnet(x_tr, y_tr, family = "binomial", alpha = 1,
                     type.measure = "auc", foldid = foldid)
    p <- as.numeric(predict(fit, newx = x_te, s = "lambda.1se", type = "response"))
    aucs[r] <- as.numeric(auc(roc(y_te, p, levels = levels(lab),
                                  direction = "<", quiet = TRUE)))
    cf <- coef(fit, s = "lambda.1se")
    picked[[r]] <- setdiff(rownames(cf)[as.numeric(cf) != 0], "(Intercept)")
    cat("Run", r, "| AUC", round(aucs[r], 3), "| genes", length(picked[[r]]), "\n")
  }
  list(aucs = aucs, picked = picked)
}

# Main comparison: all missense vs truncating
mt     <- meta$tp53_group %in% c("missense_hotspot", "missense_other", "truncating")
lab_mt <- factor(ifelse(meta$tp53_group[mt] == "truncating", "truncating", "missense"),
                 levels = c("truncating", "missense"))
table(lab_mt)
res_mt <- run_repeats2(x[mt, ], lab_mt)
cat("Missense vs truncating: mean test AUC", round(mean(res_mt$aucs), 3), "\n")
print(round(quantile(res_mt$aucs, c(0.025, 0.5, 0.975)), 3))
print(head(sort(table(unlist(res_mt$picked)), decreasing = TRUE), 15))

# ============ C. Immune hint by mutation class ============
boxplot(x[k, "INPP5D"] ~ droplevels(grp[k]), ylab = "INPP5D (log2)", xlab = "",
        main = "Immune marker INPP5D by TP53 mutation class")
print(kruskal.test(x[k, "INPP5D"] ~ droplevels(grp[k])))

saveRDS(list(meta = meta, res_mt = res_mt), "p1_step9_classes.rds")
