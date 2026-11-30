library(glmnet); library(pROC)
d    <- readRDS("p1_data.rds"); x <- d$x; y <- d$y
full <- readRDS("p1_step3_repeats.rds")      # step 3 results (all genes)

# ---- 1. Well-established p53 target genes ----
p53_targets <- c("CDKN1A","MDM2","BAX","BBC3","PMAIP1","FAS","TP53I3","GADD45A",
                 "SESN1","SESN2","RRM2B","ZMAT3","RPS27L","TNFRSF10B","FDXR","DDB2",
                 "XPC","TIGAR","CCNG1","SPATA18","AEN","PLK3","TP53INP1","BTG2",
                 "SFN","EDA2R","TRIAP1","PHLDA3","DRAM1","APAF1","PERP","SERPINB5",
                 "POLH","SULF2")
tg <- intersect(p53_targets, colnames(x))
cat(length(tg), "of", length(p53_targets), "targets found in your data\n")
x_tg <- x[, tg]

# ---- 2. Biology check: are targets lower in mutant tumours? ----
dirs <- sapply(tg, function(g) median(x[y == "mutant", g]) - median(x[y == "WT", g]))
print(sort(round(dirs, 2)))     # negative = lower in mutants (expected)

# ---- 3. Same 50 repeated splits as step 3, targets only ----
run_repeats <- function(xmat, n_rep = 50) {
  aucs <- numeric(n_rep); picked <- list()
  for (r in 1:n_rep) {
    set.seed(r)                                  # same splits as step 3
    idx_wt <- which(y == "WT"); idx_mut <- which(y == "mutant")
    test_idx <- c(sample(idx_wt,  round(0.25 * length(idx_wt))),
                  sample(idx_mut, round(0.25 * length(idx_mut))))
    x_tr <- xmat[-test_idx, ]; y_tr <- y[-test_idx]
    x_te <- xmat[ test_idx, ]; y_te <- y[ test_idx]
    foldid <- integer(length(y_tr))
    for (cls in levels(y_tr)) {
      i <- which(y_tr == cls)
      foldid[i] <- sample(rep(1:10, length.out = length(i)))
    }
    fit <- cv.glmnet(x_tr, y_tr, family = "binomial", alpha = 1,
                     type.measure = "auc", foldid = foldid)
    p <- as.numeric(predict(fit, newx = x_te, s = "lambda.1se", type = "response"))
    aucs[r] <- as.numeric(auc(roc(y_te, p, levels = c("WT", "mutant"),
                                  direction = "<", quiet = TRUE)))
    cf <- coef(fit, s = "lambda.1se")
    picked[[r]] <- setdiff(rownames(cf)[as.numeric(cf) != 0], "(Intercept)")
  }
  list(aucs = aucs, picked = picked)
}

res_tg <- run_repeats(x_tg)

# ---- 4. Compare with the full model ----
cat("p53 targets only: mean test AUC", round(mean(res_tg$aucs), 3), "\n")
print(round(quantile(res_tg$aucs, c(0.025, 0.5, 0.975)), 3))
cat("All genes:        mean test AUC", round(mean(full$aucs), 3), "\n")
diff <- full$aucs - res_tg$aucs
cat("All-genes model better in", sum(diff > 0), "of 50 splits;",
    "mean difference", round(mean(diff), 3), "\n")
boxplot(list("All genes" = full$aucs, "p53 targets only" = res_tg$aucs),
        ylab = "Test AUC", main = "TP53 status: all genes vs p53 targets")

# ---- 5. Which targets matter most? ----
print(head(sort(table(unlist(res_tg$picked)), decreasing = TRUE), 15))

saveRDS(res_tg, "p1_step4_targets.rds")
