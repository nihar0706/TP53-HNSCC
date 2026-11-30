# ============================================================
# Project 1, Step 3: Repeated splits + gene selection frequency
# Question: how good is the model honestly, and which genes
#           survive across many different train/test splits?
# Input : p1_data.rds (from Step 1)
# Output: p1_step3_repeats.rds
# ============================================================

library(glmnet)
library(pROC)
library(org.Hs.eg.db)

d <- readRDS("p1_data.rds")
x <- d$x          # tumours x genes (log2 expression)
y <- d$y          # factor: WT, mutant

n_rep  <- 50      # set to 5 first to time a single run
aucs   <- numeric(n_rep)
ngenes <- integer(n_rep)
picked <- list()

# ---- Repeat the whole split -> LASSO -> test cycle n_rep times ----
for (r in 1:n_rep) {
  set.seed(r)                                    # a different split each run

  idx_wt   <- which(y == "WT")
  idx_mut  <- which(y == "mutant")
  test_idx <- c(sample(idx_wt,  round(0.25 * length(idx_wt))),
                sample(idx_mut, round(0.25 * length(idx_mut))))

  x_tr <- x[-test_idx, ]; y_tr <- y[-test_idx]
  x_te <- x[ test_idx, ]; y_te <- y[ test_idx]

  # stratified folds: every fold keeps its share of the minority class
  foldid <- integer(length(y_tr))
  for (cls in levels(y_tr)) {
    i <- which(y_tr == cls)
    foldid[i] <- sample(rep(1:10, length.out = length(i)))
  }

  # LASSO logistic regression (L1 penalty: alpha = 1), lambda by 10-fold CV
  fit <- cv.glmnet(x_tr, y_tr, family = "binomial", alpha = 1,
                   type.measure = "auc", foldid = foldid)

  p <- as.numeric(predict(fit, newx = x_te, s = "lambda.1se", type = "response"))
  aucs[r] <- as.numeric(auc(roc(y_te, p, levels = c("WT", "mutant"),
                                direction = "<", quiet = TRUE)))

  cf <- coef(fit, s = "lambda.1se")
  g  <- setdiff(rownames(cf)[as.numeric(cf) != 0], "(Intercept)")
  picked[[r]] <- g
  ngenes[r]   <- length(g)

  cat("Run", r, "| test AUC", round(aucs[r], 3), "| genes", ngenes[r], "\n")
}

# ---- Summary 1: honest performance ----
cat("Mean test AUC:", round(mean(aucs), 3), "\n")
print(round(quantile(aucs, c(0.025, 0.5, 0.975)), 3))
hist(aucs, breaks = 15, main = "Test AUC across repeated splits", xlab = "Test AUC")
abline(v = mean(aucs), lty = 2)
summary(ngenes)

# ---- Summary 2: which genes are selected again and again? ----
# Stability selection: a gene kept in most splits is real signal,
# one kept occasionally is noise.
freq
