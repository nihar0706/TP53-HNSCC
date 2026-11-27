# ============================================================
# Project 1, Step 2: Your first LASSO model
# Can gene expression predict TP53 status in HPV-negative HNSCC?
# ============================================================

for (p in c("glmnet", "pROC")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(glmnet)
library(pROC)

d <- readRDS("p1_data.rds")
x <- d$x                      # tumours x genes (log2 expression)
y <- d$y                      # factor: WT, mutant
set.seed(42)                  # makes the random split reproducible

# ---- 1. Train/test split (75/25), stratified ----
idx_wt   <- which(y == "WT")
idx_mut  <- which(y == "mutant")
test_idx <- c(sample(idx_wt,  round(0.25 * length(idx_wt))),
              sample(idx_mut, round(0.25 * length(idx_mut))))
x_train <- x[-test_idx, ];  y_train <- y[-test_idx]
x_test  <- x[ test_idx, ];  y_test  <- y[ test_idx]
table(y_train); table(y_test)

# ---- 2. Stratified folds for cross-validation ----
foldid <- integer(length(y_train))
for (cls in levels(y_train)) {
  i <- which(y_train == cls)
  foldid[i] <- sample(rep(1:10, length.out = length(i)))
}

# ---- 3. LASSO with 10-fold cross-validation ----
cvfit <- cv.glmnet(x_train, y_train, family = "binomial", alpha = 1,
                   type.measure = "auc", foldid = foldid, keep = TRUE)
plot(cvfit)
cat("Best CV AUC:", round(max(cvfit$cvm), 3), "\n")

# ---- 4. Which genes did LASSO keep? ----
coefs <- coef(cvfit, s = "lambda.1se")
genes <- data.frame(gene = rownames(coefs), coef = as.numeric(coefs))
genes <- genes[genes$coef != 0 & genes$gene != "(Intercept)", ]
genes <- genes[order(genes$coef), ]
genes$odds_ratio_per_doubling <- round(exp(genes$coef), 3)
cat("Genes kept:", nrow(genes), "\n")
print(genes)

# ---- 5. Threshold chosen on TRAINING data only (Youden) ----
li  <- which(cvfit$lambda == cvfit$lambda.1se)
oof <- cvfit$fit.preval[, li]
if (any(oof < 0 | oof > 1)) oof <- plogis(oof)
roc_cv <- roc(y_train, oof, levels = c("WT", "mutant"), direction = "<", quiet = TRUE)
thr <- as.numeric(coords(roc_cv, "best", best.method = "youden",
                         ret = "threshold")$threshold[1])
cat("Youden threshold:", round(thr, 3), "\n")

# ---- 6. THE FINAL TEST: touch the test set once ----
p_test   <- as.numeric(predict(cvfit, newx = x_test, s = "lambda.1se", type = "response"))
roc_test <- roc(y_test, p_test, levels = c("WT", "mutant"), direction = "<", quiet = TRUE)
cat("TEST AUC:", round(auc(roc_test), 3), "\n")
print(ci.auc(roc_test))
pred <- factor(ifelse(p_test >= thr, "mutant", "WT"), levels = c("WT", "mutant"))
cm   <- table(Predicted = pred, Truth = y_test)
print(cm)
cat("Sensitivity (mutant recall):", round(cm["mutant","mutant"] / sum(cm[, "mutant"]), 3), "\n")
cat("Specificity (WT recall):    ", round(cm["WT","WT"] / sum(cm[, "WT"]), 3), "\n")

# ---- 7. Baseline: does ML beat simple biology? ----
bio_genes <- intersect(c("CDKN1A", "MDM2"), colnames(x))
base <- glm(y ~ ., family = binomial,
            data = data.frame(y = y_train, x_train[, bio_genes, drop = FALSE]))
print(summary(base)$coefficients)
p_base   <- predict(base, type = "response",
                    newdata = data.frame(x_test[, bio_genes, drop = FALSE]))
roc_base <- roc(y_test, p_base, levels = c("WT", "mutant"), direction = "<", quiet = TRUE)
cat("Baseline TEST AUC:", round(auc(roc_base), 3), "\n")

plot(roc_test, main = "TP53 status, test set")
lines(roc_base, col = "grey50", lty = 2)
legend("bottomright", lty = c(1, 2), col = c("black", "grey50"),
       legend = c(paste("LASSO, AUC =", round(auc(roc_test), 2)),
                  paste("CDKN1A + MDM2, AUC =", round(auc(roc_base), 2))))

# ---- 8. Save ----
write.csv(genes, "p1_lasso_genes.csv", row.names = FALSE)
saveRDS(list(cvfit = cvfit, test_idx = test_idx, thr = thr, genes = genes),
        "p1_step2_results.rds")