###############################################################################
# STAT 6545 - Section 4.6 Cluster Analysis  (version 4)
#   * All 12 clustering variables (6 financial / usage + 6 spending shares).
#   * Main solution K = 3 (largest silhouette on the 12 variables, CH almost tied
#     with K = 2); K = 4 is reported for comparison (profiles, centroids,
#     K3 x K4 cross-tab, card type / occupation association, figure 07).
# Synthetic credit card customer behavior data (n = 50,000)
#
# How the size problem is handled - every method now labels ALL customers:
#   * K-means, DBSCAN, grid method ............ run on all 50,000 (no distance matrix)
#   * Ward, single linkage .................... all 50,000 with fastcluster::hclust.vector
#                                               (distances computed on the fly, O(n) memory)
#   * Gaussian mixtures ....................... model + G chosen by BIC on a 5,000 sample,
#                                               then refitted by EM on all 50,000
#                                               (Johnson & Wichern Sec. 12.5; not in the notes)
#   * Two-stage Ward .......................... K-means with 500 centres on all customers,
#                                               then Ward on the centres weighted by size
#   * Complete, average linkage, HDBSCAN ...... need the full distance matrix, so they are run
#                                               on B = 10 random sub-samples of 5,000; each
#                                               solution is extended to all customers
#                                               (nearest sampled customer / HDBSCAN predict);
#                                               results reported as mean (SD) over the 10 runs,
#                                               run-to-run agreement by ARI, and the most
#                                               typical run kept as the final solution
#
#   0. Setup and clustering variables      5. Grid-based method (PC1-PC3)
#   1. K-means baseline, choosing K         6. Comparison of methods (all customers)
#   2. Hierarchical methods                 7. Profiles and cross-tabs
#   3. Gaussian mixtures (EM, BIC)          8. Sensitivity and stability
#   4. Density-based methods                9. Figures and output
#                                           7B. K = 4 comparison
#
# Packages: cluster, mclust, dbscan, fastcluster.   Run time about 10-12 minutes.
###############################################################################
pkgs <- c("cluster", "mclust", "dbscan", "fastcluster")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressMessages({library(cluster); library(mclust); library(dbscan); library(fastcluster)})
set.seed(6542)
## All output goes to ./cluster_output :
##   cluster_output/results.txt      full printed log of every step
##   cluster_output/tables/*.csv     every table, one file each (open in Excel / R)
##   cluster_output/figures/*.pdf    all plots
##   cluster_output/customer_clusters.csv   cluster label of every customer, every method
dir.create("cluster_output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("cluster_output/figures", recursive = TRUE, showWarnings = FALSE)
save_tab <- function(x, name, rn = TRUE)
  write.csv(x, file.path("cluster_output/tables", paste0(name, ".csv")), row.names = rn)
sink("cluster_output/results.txt", split = TRUE)

## ---- 0. Data and clustering variables ---------------------------------------
cc <- read.csv("synthetic_credit_card_customer_behavior_dataset.csv", stringsAsFactors = TRUE)
N  <- nrow(cc)
cat_cols <- c("Online_Shopping_Spending", "Grocery_Spending", "Fuel_Spending",
              "Dining_Spending", "Travel_Spending", "Entertainment_Spending",
              "Utility_Bill_Spending")
shares <- cc[, cat_cols] / rowSums(cc[, cat_cols])
names(shares) <- sub("_Spending", "_Share", cat_cols)

X <- data.frame(log_Income         = log1p(cc$Annual_Income),
                Credit_Utilization = cc$Credit_Utilization,
                Payment_Ratio      = cc$Payment_Ratio,
                Credit_Score       = cc$Credit_Score,
                # Spending relative to income (monthly spending / annual income),
                # used instead of log spending: log spending had r = 0.96 with
                # log income and counted "financial size" twice. The ratio is
                # nearly symmetric (skewness 0.18), so it is not logged.
                Spend_to_Income    = cc$Monthly_Spending / cc$Annual_Income,
                Transactions       = cc$Monthly_Transactions,
                shares)
# The seven shares sum to 1 -> one is an exact linear function of the others,
# which makes W singular (|W| = 0, W^{-1} undefined in the K criteria of
# Sec. 12.4) and the mixture covariance matrices singular. Utility share is dropped.
X$Utility_Bill_Share <- NULL

R <- cor(X)
cat("Correlations above 0.5 in absolute value among clustering variables:\n")
hi <- which(abs(R) > 0.5 & upper.tri(R), arr.ind = TRUE)
print(data.frame(v1 = rownames(R)[hi[, 1]], v2 = colnames(R)[hi[, 2]], r = round(R[hi], 3)))

Z <- scale(X)                                     # all 12 clustering variables
p <- ncol(Z)
lab_short <- c("log Income", "Utilization", "Pay ratio", "Credit score", "Spend/Income",
               "Transactions", "Online sh.", "Grocery sh.", "Fuel sh.", "Dining sh.",
               "Travel sh.", "Entert. sh.")
cat("\nClustering variables (p =", p, "):", paste(colnames(Z), collapse = ", "), "\n")

## Evaluation sample: the exact silhouette needs pairwise distances, so it is
## computed for every method on the same 5,000 customers. A "simplified"
## silhouette (distances to centroids, no distance matrix) is computed on all.
n_s <- 5000
S   <- sample(N, n_s)
DS  <- dist(Z[S, ])

## Representativeness of the evaluation sample: standardized means ~ 0, SDs ~ 1
cat("\nEvaluation sample vs full data: max |mean| =", round(max(abs(colMeans(Z[S, ]))), 3),
    ", SD range =", paste(round(range(apply(Z[S, ], 2, sd)), 3), collapse = " - "), "\n")

sil_of <- function(g, D = DS) {          # exact mean silhouette; noise (0) excluded
  keep <- g > 0
  if (length(unique(g[keep])) < 2) return(NA)
  mean(silhouette(as.integer(factor(g[keep])), as.dist(as.matrix(D)[keep, keep]))[, 3])
}
simp_sil <- function(Zm, g) {            # simplified silhouette on all customers
  keep <- g > 0; g <- g[keep]; Zm <- Zm[keep, , drop = FALSE]
  if (length(unique(g)) < 2) return(NA)
  C  <- rowsum(Zm, g) / as.vector(table(g))
  D2 <- sapply(seq_len(nrow(C)), function(k) colSums((t(Zm) - C[k, ])^2))
  own <- match(g, rownames(C))
  a <- sqrt(D2[cbind(seq_along(g), own)]); D2[cbind(seq_along(g), own)] <- Inf
  b <- sqrt(apply(D2, 1, min))
  mean((b - a) / pmax(a, b))
}
CH_of <- function(Zm, g) {               # Calinski-Harabasz
  g <- as.integer(factor(g)); k <- max(g); n <- nrow(Zm)
  W <- sum(sapply(split(seq_len(n), g), function(i) sum(scale(Zm[i, , drop = FALSE], scale = FALSE)^2)))
  B <- sum(scale(Zm, scale = FALSE)^2) - W
  (B / (k - 1)) / (W / (n - k))
}
size_str <- function(g) paste(sort(as.vector(table(g[g > 0])), decreasing = TRUE), collapse = "/")
mean_sd  <- function(x) sprintf("%.3f (%.3f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
pair_ari <- function(L) {                # all pairwise ARIs among a list of labelings
  pr <- combn(length(L), 2)
  apply(pr, 2, function(ij) adjustedRandIndex(L[[ij[1]]], L[[ij[2]]]))
}
typical_run <- function(L) {             # run with the highest mean ARI to the others
  A <- matrix(1, length(L), length(L)); pr <- combn(length(L), 2)
  a <- pair_ari(L); A[t(pr)] <- a; A[t(pr[2:1, ])] <- a
  which.max(rowMeans(A))
}

## ---- 1. K-means baseline (all 50,000 customers) -----------------------------
Ks <- 2:10
km_fit <- function(k, Zm = Z) kmeans(Zm, k, nstart = 10, iter.max = 300, algorithm = "MacQueen")
km <- lapply(Ks, km_fit)

## Criteria from the Chapter 12 notes (Sec. 12.4.1): with W = within-cluster and
## B = between-cluster SSCP matrices, choose K with small |W| / |W + B| and
## large tr(W^{-1} B).
T_mat <- crossprod(scale(Z, scale = FALSE))            # W + B (total SSCP)
W_of  <- function(g) Reduce(`+`, lapply(split(seq_len(N), g),
                                        function(i) crossprod(scale(Z[i, , drop = FALSE], scale = FALSE))))
notes_crit <- t(sapply(km, function(f) { W <- W_of(f$cluster)
c(Wilks   = exp(determinant(W)$modulus - determinant(T_mat)$modulus),   # |W|/|W+B|
  trW_inv_B = sum(diag(solve(W, T_mat - W)))) }))                     # tr(W^-1 B)

km_tab <- data.frame(K = Ks,
                     WSS = sapply(km, `[[`, "tot.withinss"),
                     CH  = sapply(km, function(f) (f$betweenss / (length(f$size) - 1)) / (f$tot.withinss / (N - length(f$size)))),
                     notes_crit,
                     Sil = sapply(km, function(f) sil_of(f$cluster[S])),
                     SimpSil_all = sapply(km, function(f) simp_sil(Z, f$cluster)))
cat("\nK-means on all customers: choosing K\n"); print(round(km_tab, 3))

K  <- 3   # main solution: largest silhouette (previous run 0.110), CH almost tied
# with K = 2 (6,095 vs 6,289). Check km_tab above.
K2 <- 4   # comparison solution (Section 7B)

## ---- 2. Hierarchical methods --------------------------------------------------
## 2A. Ward and single linkage on ALL customers (fastcluster, no stored matrix)
t0 <- Sys.time()
hc_ward   <- hclust.vector(Z, method = "ward")     # merge cost = increase in ESS
hc_single <- hclust.vector(Z, method = "single")   # minimum spanning tree
cat("\nWard + single linkage on all", N, "customers took",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
ward_lv <- rev(hc_ward$height)
cat("Ward (all customers): last 10 fusion levels\n"); print(round(ward_lv[1:10], 1))
cat("Differences between successive fusion levels:\n"); print(round(-diff(ward_lv[1:10]), 1))
lab_ward   <- cutree(hc_ward, K)
lab_single <- cutree(hc_single, K)
cat("Ward sizes:", size_str(lab_ward), "  Single linkage sizes:", size_str(lab_single), "\n")
ward_tab <- t(sapply(Ks, function(k) { g <- cutree(hc_ward, k)
c(K = k, CH = CH_of(Z, g), Sil = sil_of(g[S]), SimpSil_all = simp_sil(Z, g)) }))
cat("Ward on all customers: indices by K\n"); print(round(ward_tab, 3))

## 2B. Two-stage Ward: 500 K-means "micro-clusters", then Ward on the centres
pre <- kmeans(Z, centers = 500, nstart = 1, iter.max = 100, algorithm = "MacQueen")
hc_2s <- hclust(dist(pre$centers), method = "ward.D2", members = pre$size)
lab_2s <- cutree(hc_2s, K)[pre$cluster]
cat("\nTwo-stage Ward (500 centres): sizes", size_str(lab_2s),
    "  ARI with full-data Ward:", round(adjustedRandIndex(lab_2s, lab_ward), 3), "\n")

## 2C. Complete and average linkage: B sub-samples of 5,000, extended to all
B <- 10
extend_nn <- function(ZSb, gb) gb[kNN(ZSb, k = 1, query = Z)$id[, 1]]   # nearest sampled customer
rep_hier <- function(method) {
  runs <- lapply(1:B, function(b) {
    s <- sample(N, n_s); D <- dist(Z[s, ])
    h <- hclust(D, method = method); g <- cutree(h, K)
    list(full = extend_nn(Z[s, ], g),
         stats = c(sil = sil_of(g, D), coph = cor(cophenetic(h), D),
                   largest_pct = 100 * max(table(g)) / n_s,
                   smallest_n = min(table(g))))
  })
  st <- t(sapply(runs, `[[`, "stats")); full <- lapply(runs, `[[`, "full")
  list(stats = st, full = full, ari = pair_ari(full), typical = full[[typical_run(full)]])
}
rep_comp <- rep_hier("complete")
rep_avg  <- rep_hier("average")
for (nm in c("Complete", "Average")) {
  r <- if (nm == "Complete") rep_comp else rep_avg
  cat("\n", nm, " linkage over ", B, " sub-samples of ", n_s, ": mean (SD)\n", sep = "")
  print(apply(r$stats, 2, mean_sd), quote = FALSE)
  cat("Run-to-run agreement (ARI on all customers):", mean_sd(r$ari), "\n")
}

## ---- 3. Gaussian mixtures (Johnson & Wichern Sec. 12.5) ----------------------
## f(z) = sum_k pi_k N_p(z; mu_k, Sigma_k), fitted by EM; model chosen by
## BIC = 2 ln L_max - (#parameters) ln n  (larger is better in mclust).
## Step 1 (model search): 14 covariance structures x G = 1..10 on the
##   5,000-customer evaluation sample (140 fits on all customers take ~20 min).
## Step 2 (final fit): the chosen model, and the best model with G = K, refitted
##   by EM on ALL 50,000 customers (a random subset only initialises EM).
mc_s <- Mclust(Z[S, ], G = 1:10, verbose = FALSE)
cat("\nGaussian mixtures, model search on the evaluation sample:\n"); print(summary(mc_s$BIC, k = 5))
bic_best_G <- apply(mc_s$BIC, 1, max, na.rm = TRUE)
cat("Best BIC for each G:\n"); print(round(bic_best_G, 1))
mc <- Mclust(Z, G = mc_s$G, modelNames = mc_s$modelName,
             initialization = list(subset = sample(N, 2000)), verbose = FALSE)
cat("Refitted on all customers:", mc$modelName, "G =", mc$G, " sizes", size_str(mc$classification), "\n")
cat("Share of customers with max posterior < 0.8:", round(mean(apply(mc$z, 1, max) < 0.8), 3), "\n")
mc_K <- Mclust(Z, G = K, initialization = list(subset = sample(N, 2000)), verbose = FALSE)
cat("Mixture with G = K on all customers:", mc_K$modelName, " sizes", size_str(mc_K$classification), "\n")

## ---- 4. Density-based ---------------------------------------------------------
minPts <- 2 * p
kd <- kNNdist(Z[S, ], k = minPts - 1)
eps_grid <- quantile(kd, c(0.50, 0.75, 0.90, 0.95))
db_tab <- t(sapply(eps_grid, function(e) {
  f <- dbscan(Z, eps = e, minPts = minPts)
  c(eps = e, clusters = max(f$cluster), noise_pct = 100 * mean(f$cluster == 0),
    largest_pct = 100 * max(table(f$cluster[f$cluster > 0])) / N)
}))
rownames(db_tab) <- names(eps_grid)
cat("\nDBSCAN (all customers, minPts =", minPts, "):\n"); print(round(db_tab, 3))
db <- dbscan(Z, eps = eps_grid[["90%"]], minPts = minPts)

## HDBSCAN: B sub-samples; clusters (if any) extended to all with predict()
hd_runs <- lapply(1:B, function(b) {
  s <- sample(N, n_s); f <- hdbscan(Z[s, ], minPts = 50)
  full <- if (max(f$cluster) > 0) predict(f, newdata = Z, data = Z[s, ]) else rep(0L, N)
  list(full = full, stats = c(clusters = max(f$cluster), noise_pct = 100 * mean(f$cluster == 0)))
})
hd_stats <- t(sapply(hd_runs, `[[`, "stats"))
cat("\nHDBSCAN (minPts = 50) over", B, "sub-samples: mean (SD)\n")
print(apply(hd_stats, 2, mean_sd), quote = FALSE)
hd_minpts <- t(sapply(c(25, 100, 200), function(m) { f <- hdbscan(Z[S, ], minPts = m)
c(minPts = m, clusters = max(f$cluster), noise_pct = 100 * mean(f$cluster == 0)) }))
cat("HDBSCAN, other minPts (evaluation sample):\n"); print(hd_minpts)
hd_full <- hd_runs[[1]]$full

## ---- 5. Grid-based (CLIQUE/STING-type) on leading PCs -------------------------
pc <- prcomp(Z)
cat("\nPC variance proportions:\n"); print(round(summary(pc)$importance[2:3, 1:6], 3))
grid_cluster <- function(Sc, g, tau) {
  # cut each axis into g intervals; a cell is dense if its count exceeds tau x the
  # count expected under a uniform spread; dense cells sharing a face are joined
  d <- ncol(Sc)
  cell <- sapply(1:d, function(j) {
    b <- seq(min(Sc[, j]), max(Sc[, j]), length.out = g + 1)
    pmin(findInterval(Sc[, j], b, rightmost.closed = TRUE), g) })
  key <- apply(cell, 1, paste, collapse = ",")
  cnt <- table(key); dense <- names(cnt)[cnt > tau * nrow(Sc) / g^d]
  if (!length(dense)) return(rep(0L, nrow(Sc)))
  dc <- do.call(rbind, lapply(strsplit(dense, ","), as.integer))
  comp <- rep(0L, length(dense)); cl <- 0L
  for (s in seq_along(dense)) if (comp[s] == 0L) {
    cl <- cl + 1L; comp[s] <- cl; q <- s
    while (length(q)) { u <- q[1]; q <- q[-1]
    nb <- which(comp == 0L & rowSums(abs(sweep(dc, 2, dc[u, ]))) == 1)
    comp[nb] <- cl; q <- c(q, nb) }
  }
  out <- comp[match(key, dense)]; out[is.na(out)] <- 0L; out
}
PCs <- pc$x[, 1:3]
gr_tab <- do.call(rbind, lapply(c(8, 12, 16), function(g) do.call(rbind, lapply(c(1, 2, 4, 8), function(tau) {
  f <- grid_cluster(PCs, g, tau)
  data.frame(g = g, tau = tau, clusters = max(f), noise_pct = 100 * mean(f == 0),
             largest_pct = if (max(f)) 100 * max(table(f[f > 0])) / N else 0) }))))
cat("\nGrid method on PC1-PC3:\n"); print(round(gr_tab, 2))
gr <- grid_cluster(PCs, 12, 2)

## ---- 6. Comparison of methods (all 50,000 customers) -------------------------
km_K <- km[[which(Ks == K)]]
labs <- list(`K-means`          = km_K$cluster,
             `Ward (all)`       = lab_ward,
             `Ward (two-stage)` = lab_2s,
             `Single (all)`     = lab_single,
             Complete           = rep_comp$typical,
             Average            = rep_avg$typical,
             `GMM (G = K)`      = mc_K$classification,
             `GMM (BIC)`        = mc$classification,
             DBSCAN             = db$cluster,
             HDBSCAN            = hd_full,
             Grid               = gr)
cmp <- data.frame(Method = names(labs),
                  Clusters    = sapply(labs, function(g) length(unique(g[g > 0]))),
                  Noise_pct   = sapply(labs, function(g) round(100 * mean(g == 0), 2)),
                  Sil_sample  = sapply(labs, function(g) sil_of(g[S])),
                  SimpSil_all = sapply(labs, function(g) simp_sil(Z, g)),
                  Sizes       = sapply(labs, size_str), row.names = NULL)
cat("\nComparison (K =", K, "where K is an input; all", N, "customers):\n"); print(cmp, digits = 3)
ari <- outer(names(labs), names(labs), Vectorize(function(a, b) adjustedRandIndex(labs[[a]], labs[[b]])))
dimnames(ari) <- list(names(labs), names(labs))
cat("\nAdjusted Rand index between methods (all customers):\n"); print(round(ari, 2))

## ---- 7. Profiles of the final K-means clusters ------------------------------
cl  <- km_K$cluster
ord <- order(tapply(cc$Annual_Income, cl, median))          # number clusters by income
cl  <- match(cl, ord)
prof_vars <- c("Annual_Income", "Monthly_Spending", "Monthly_Transactions", "Credit_Utilization",
               "Payment_Ratio", "Credit_Score", "Credit_Limit", "Age", "Cash_Advance_Amount")
prof <- rbind(sapply(split(cc[, prof_vars], cl), function(d) sapply(d, median)),
              Spend_to_Income = tapply(X$Spend_to_Income, cl, median),
              n = as.vector(table(cl)))
cat("\nCluster medians (original units):\n"); print(round(prof, 2))
cat("\nMean spending shares by cluster:\n"); print(round(sapply(split(shares, cl), colMeans), 3))
cent <- km_K$centers[ord, ]; rownames(cent) <- 1:K
cat("\nStandardized centroids:\n"); print(round(cent, 2))
Fv <- sapply(colnames(Z), function(v) anova(lm(Z[, v] ~ factor(cl)))$`F value`[1])
cat("\nUnivariate F-ratios:\n"); print(round(sort(Fv, decreasing = TRUE), 1))

cramer <- function(t) sqrt(suppressWarnings(chisq.test(t))$statistic / (sum(t) * (min(dim(t)) - 1)))
for (v in c("Card_Type", "Occupation", "Gender")) {
  t <- table(Cluster = cl, cc[[v]])
  cat("\n", v, " by cluster (row %), chi-square p =", format.pval(chisq.test(t)$p.value),
      ", Cramer's V =", round(cramer(t), 3), "\n"); print(round(100 * prop.table(t, 1), 1))
}

## ---- 7B. Comparison solution: K = 4 -----------------------------------------
km_K2 <- km[[which(Ks == K2)]]
cl2   <- match(km_K2$cluster, order(tapply(cc$Annual_Income, km_K2$cluster, median)))
prof2 <- rbind(sapply(split(cc[, prof_vars], cl2), function(d) sapply(d, median)),
               Spend_to_Income = tapply(X$Spend_to_Income, cl2, median),
               n = as.vector(table(cl2)))
cat("\nK =", K2, "comparison: cluster medians (original units):\n"); print(round(prof2, 2))
cent2 <- km_K2$centers[order(tapply(cc$Annual_Income, km_K2$cluster, median)), ]; rownames(cent2) <- 1:K2
cat("K =", K2, "standardized centroids:\n"); print(round(cent2, 2))
k3k4 <- table(K3 = cl, K4 = cl2)
cat("\nHow the K =", K, "clusters split into K =", K2, "clusters (counts):\n"); print(k3k4)
cat("ARI between K =", K, "and K =", K2, ":", round(adjustedRandIndex(cl, cl2), 3), "\n")
for (v in c("Card_Type", "Occupation")) {
  t <- table(Cluster = cl2, cc[[v]])
  cat("K =", K2, ":", v, "Cramer's V =", round(cramer(t), 3), "\n")
}

## ---- 8. Sensitivity and stability -------------------------------------------
sens <- data.frame(Check = character(), Result = character())
add_sens <- function(check, result) {
  cat(check, ":", result, "\n"); sens[nrow(sens) + 1, ] <<- c(check, result) }
cat("\n")
km_again <- km_fit(K)
add_sens("K-means rerun from new random starts, ARI",
         round(adjustedRandIndex(km_K$cluster, km_again$cluster), 3))
# Perturbation check from Sec. 12.3.5 (evaluation sample, to keep run time down)
Zp <- Z[S, ] + matrix(rnorm(length(Z[S, ]), sd = 0.05), n_s)
add_sens("Ward under small perturbation (sd 0.05, evaluation sample), ARI",
         round(adjustedRandIndex(cutree(hclust(DS, "ward.D2"), K), cutree(hclust(dist(Zp), "ward.D2"), K)), 3))

# Outlier check (Sec. 12.3.5: clustering methods are sensitive to outliers).
# Outliers: squared generalized distance (z - zbar)' R^{-1} (z - zbar) > chi2_p(0.01).
d2  <- mahalanobis(Z, colMeans(Z), cov(Z))
is_out <- d2 > qchisq(0.99, p)
add_sens(sprintf("Outliers (d^2 > %.2f)", qchisq(0.99, p)),
         sprintf("%d customers (%.1f%%)", sum(is_out), 100 * mean(is_out)))
km_noOut <- km_fit(K, Z[!is_out, ])
add_sens("K-means without outliers, ARI with main (same customers)",
         round(adjustedRandIndex(km_K$cluster[!is_out], km_noOut$cluster), 3))
keepS <- !is_out[S]
add_sens("Ward without outliers (evaluation sample), ARI with Ward with outliers",
         round(adjustedRandIndex(cutree(hclust(DS, "ward.D2"), K)[keepS],
                                 cutree(hclust(dist(Z[S, ][keepS, ]), "ward.D2"), K)), 3))
km_sub <- lapply(1:B, function(b) { s <- sample(N, n_s)
f <- kmeans(Z[s, ], K, nstart = 10, iter.max = 300, algorithm = "MacQueen")
max.col(-sapply(1:K, function(k) colSums((t(Z) - f$centers[k, ])^2))) })
add_sens(paste("K-means fitted on", B, "sub-samples: run-to-run ARI, mean (SD)"), mean_sd(pair_ari(km_sub)))
add_sens(paste("K-means fitted on", B, "sub-samples: ARI with full-data K-means, mean (SD)"),
         mean_sd(sapply(km_sub, adjustedRandIndex, km_K$cluster)))
Z_logSp <- Z; Z_logSp[, "Spend_to_Income"] <- scale(log1p(cc$Monthly_Spending))
km_logSp <- km_fit(K, Z_logSp)
add_sens("Previous version (log spending instead of spending/income), ARI with main",
         round(adjustedRandIndex(km_K$cluster, km_logSp$cluster), 3))
km_noSp <- km_fit(K, Z[, colnames(Z) != "Spend_to_Income"])
add_sens("Drop spending/income altogether, ARI with main",
         round(adjustedRandIndex(km_K$cluster, km_noSp$cluster), 3))
Z_fin <- Z[, 1:6]
km_fin <- km_fit(K, Z_fin)
add_sens("Financial/usage variables only (no shares), ARI with main",
         round(adjustedRandIndex(km_K$cluster, km_fin$cluster), 3))
add_sens("Financial/usage variables only (no shares), silhouette",
         round(sil_of(km_fin$cluster[S], dist(Z_fin[S, ])), 3))
fin_tab <- t(sapply(2:6, function(k) { f <- km_fit(k, Z_fin)
c(K = k, CH = CH_of(Z_fin, f$cluster), Sil = sil_of(f$cluster[S], dist(Z_fin[S, ]))) }))
cat("Financial/usage-only K-means:\n"); print(round(fin_tab, 3))

## ---- Save every table as its own CSV file ------------------------------------
save_tab(data.frame(v1 = rownames(R)[hi[, 1]], v2 = colnames(R)[hi[, 2]], r = round(R[hi], 3)),
         "00_high_correlations", rn = FALSE)
save_tab(round(R, 3), "00_correlation_matrix")
save_tab(round(km_tab, 4), "01_kmeans_choosing_K", rn = FALSE)
save_tab(data.frame(merge = 1:10, fusion_level = round(ward_lv[1:10], 2),
                    drop_to_next = round(c(-diff(ward_lv[1:11])), 2)), "02a_ward_fusion_levels", rn = FALSE)
save_tab(round(ward_tab, 4), "02b_ward_indices_by_K", rn = FALSE)
save_tab(data.frame(Method = c("Complete", "Average"),
                    rbind(apply(rep_comp$stats, 2, mean_sd), apply(rep_avg$stats, 2, mean_sd)),
                    run_to_run_ARI = c(mean_sd(rep_comp$ari), mean_sd(rep_avg$ari))),
         "02c_complete_average_subsamples_mean_sd", rn = FALSE)
save_tab(data.frame(Method = rep(c("Complete", "Average"), each = B), run = rep(1:B, 2),
                    round(rbind(rep_comp$stats, rep_avg$stats), 4)),
         "02d_complete_average_each_run", rn = FALSE)
save_tab(round(matrix(unclass(mc_s$BIC), nrow(mc_s$BIC), dimnames = dimnames(mc_s$BIC)), 1),
         "03a_gmm_BIC_by_G_and_model")
save_tab(data.frame(Fit = c("BIC choice (all customers)", "G = K (all customers)"),
                    Model = c(mc$modelName, mc_K$modelName), G = c(mc$G, mc_K$G),
                    Sizes = c(size_str(mc$classification), size_str(mc_K$classification)),
                    Uncertain_share = round(c(mean(apply(mc$z, 1, max) < 0.8),
                                              mean(apply(mc_K$z, 1, max) < 0.8)), 3)),
         "03b_gmm_final_fits", rn = FALSE)
save_tab(round(db_tab, 4), "04a_dbscan")
save_tab(data.frame(run = 1:B, hd_stats), "04b_hdbscan_subsamples", rn = FALSE)
save_tab(hd_minpts, "04c_hdbscan_minPts", rn = FALSE)
save_tab(round(gr_tab, 3), "05_grid_method", rn = FALSE)
save_tab(transform(cmp, Sil_sample = round(Sil_sample, 4), SimpSil_all = round(SimpSil_all, 4)),
         "06a_method_comparison", rn = FALSE)
save_tab(round(ari, 3), "06b_ARI_between_methods")
save_tab(round(prof, 2), "07a_cluster_medians")
save_tab(round(sapply(split(shares, cl), colMeans), 4), "07b_cluster_spending_shares")
save_tab(round(cent, 3), "07c_cluster_centroids_standardized")
save_tab(data.frame(Variable = names(Fv), F = round(Fv, 1))[order(-Fv), ], "07d_F_ratios", rn = FALSE)
for (v in c("Card_Type", "Occupation", "Gender")) {
  t <- table(Cluster = cl, cc[[v]])
  save_tab(as.data.frame.matrix(t), paste0("07e_crosstab_", v, "_counts"))
  save_tab(round(100 * prop.table(t, 1), 1), paste0("07e_crosstab_", v, "_row_pct"))
}
save_tab(round(prof2, 2), "07f_K4_cluster_medians")
save_tab(round(cent2, 3), "07g_K4_centroids_standardized")
save_tab(as.data.frame.matrix(k3k4), "07h_K3_by_K4_crosstab")
save_tab(sens, "08a_sensitivity_stability", rn = FALSE)
save_tab(round(fin_tab, 4), "08b_kmeans_financial_only", rn = FALSE)
sink()

## ---- 9. Figures and output ------------------------------------------------------
cols <- c("#2E6F9E", "#D1495B", "#EDAE49", "#66A182", "#8D6A9F", "#00798C")   # 4 = green, not teal
pdf("cluster_output/figures/01_choosing_K.pdf", width = 10, height = 3.2)
par(mfrow = c(1, 3), mar = c(4, 4.2, 2.5, 1))
plot(Ks, km_tab$WSS / 1e3, type = "b", pch = 19, xlab = "K", ylab = "Within-cluster SS (thousands)", main = "(a) Elbow")
plot(Ks, km_tab$CH, type = "b", pch = 19, xlab = "K", ylab = "Calinski-Harabasz", main = "(b) Calinski-Harabasz")
matplot(Ks, cbind(km_tab$Sil, ward_tab[, "Sil"]), type = "b", pch = 19, lty = 1,
        col = cols[1:2], xlab = "K", ylab = "Mean silhouette width", main = "(c) Silhouette")
legend("topright", c("K-means", "Ward (all customers)"), col = cols[1:2], pch = 19, bty = "n")
dev.off()

# Dendrograms: full-data trees have 50,000 leaves, so the plot shows Ward's
# two-stage tree (500 centres) and the typical-looking trees on the evaluation sample.
pdf("cluster_output/figures/02_dendrograms.pdf", width = 10, height = 6.5)
par(mfrow = c(2, 2), mar = c(1, 4.2, 2.5, 1))
plot(hc_2s, labels = FALSE, hang = -1, main = "(a) Ward, two-stage (500 centres, all customers)",
     xlab = "", sub = "", ylab = "Fusion level"); rect.hclust(hc_2s, k = K, border = cols[1:K])
for (m in c("single", "complete", "average")) {
  h <- hclust(DS, m)
  plot(h, labels = FALSE, hang = -1, xlab = "", sub = "", ylab = "Fusion level",
       main = paste0("(", letters[match(m, c("single", "complete", "average")) + 1], ") ",
                     tools::toTitleCase(m), " linkage (evaluation sample)"))
}
dev.off()

pdf("cluster_output/figures/03_ward_fusion_bic.pdf", width = 10, height = 3.6)
par(mfrow = c(1, 2), mar = c(4, 4.2, 2.5, 1))
plot(1:15, ward_lv[1:15], type = "b", pch = 19, xlab = "Number of clusters before the merge",
     ylab = "Ward fusion level", main = "(a) Ward (all customers): last 15 fusion levels")
abline(v = K + 0.5, lty = 3)
plot(1:10, bic_best_G, type = "b", pch = 19, xlab = "Number of components G",
     ylab = "Best BIC over covariance models", main = "(b) Gaussian mixtures (evaluation sample): BIC")
dev.off()

pdf("cluster_output/figures/04_ari_runs.pdf", width = 10, height = 3.6)
par(mfrow = c(1, 1), mar = c(4, 9, 2.5, 1))
boxplot(list(`K-means\n(sub-samples)` = pair_ari(km_sub), Complete = rep_comp$ari, Average = rep_avg$ari),
        horizontal = TRUE, las = 1, xlab = "Adjusted Rand index between runs (all customers)",
        main = paste("Agreement between solutions from", B, "different sub-samples"), ylim = c(0, 1))
dev.off()

sub <- S[1:3000]
# 12 clearly distinct colours (grey is reserved for noise); K-means uses the
# income-ordered numbering of the profiles, so colours match figure 06.
pal12 <- c("#2E6F9E", "#D1495B", "#EDAE49", "#66A182", "#8D6A9F", "#00798C",
           "#E07A5F", "#3D405B", "#A0522D", "#F28AC0", "#7F7F00", "#56B4E9")
pdf("cluster_output/figures/05_pc_scatter_methods.pdf", width = 10, height = 7)
par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1))
show <- list(`(a) K-means` = cl, `(b) Ward` = labs$`Ward (all)`,
             `(c) Complete` = labs$Complete, `(d) Gaussian mixture, BIC` = labs$`GMM (BIC)`,
             `(e) DBSCAN` = labs$DBSCAN, `(f) Grid, PC1-PC3` = labs$Grid)
for (i in seq_along(show)) {
  g <- show[[i]][sub]
  plot(pc$x[sub, 1:2], col = ifelse(g == 0, "grey80", pal12[pmax(g, 1)]), pch = 16, cex = 0.45,
       xlab = "PC1", ylab = "PC2", main = names(show)[i])
  k <- sort(unique(g))
  legend("bottomleft", legend = ifelse(k == 0, "noise", k), col = ifelse(k == 0, "grey80", pal12[pmax(k, 1)]),
         pch = 16, cex = 0.7, ncol = ceiling(length(k) / 4), bty = "n", title = "Cluster", title.cex = 0.7)
}
dev.off()

pdf("cluster_output/figures/06_profiles.pdf", width = 10, height = 4.6)
par(mar = c(7.5, 4.2, 2, 1))
matplot(t(cent), type = "b", lty = 1, pch = 19, col = cols[1:K], xaxt = "n", xlab = "",
        ylab = "Cluster centroid (standardized)", main = "Standardized K-means centroids")
axis(1, at = 1:p, labels = lab_short, las = 2, cex.axis = 0.85); abline(h = 0, col = "grey")
legend("topright", paste("Cluster", 1:K), col = cols[1:K], pch = 19, lty = 1, bty = "n", cex = 0.85)
dev.off()

## Segments on two interpretable axes: financial size and credit behaviour
## (credit index = mean of z(payment ratio), z(credit score), -z(utilization);
## higher = better credit behaviour). K = 3 (main) and K = 4 side by side.
size_idx   <- Z[, "log_Income"]
credit_idx <- (Z[, "Payment_Ratio"] + Z[, "Credit_Score"] - Z[, "Credit_Utilization"]) / 3
pdf("cluster_output/figures/07_size_vs_credit_K3_K4.pdf", width = 10, height = 4.6)
par(mfrow = c(1, 2), mar = c(4, 4.2, 2.5, 1))
for (g_all in list(cl, cl2)) {
  kk <- max(g_all); g <- g_all[sub]
  plot(size_idx[sub], credit_idx[sub], col = pal12[g], pch = 16, cex = 0.45,
       xlab = "Financial size (z of log income)", ylab = "Credit-behaviour index",
       main = paste0("K-means, K = ", kk, if (kk == K) " (main)" else " (comparison)"))
  abline(h = 0, v = 0, col = "grey60", lty = 3)
  legend("bottomright", paste("Cluster", 1:kk), col = pal12[1:kk], pch = 16, bty = "n", cex = 0.75)
}
dev.off()

out <- data.frame(Customer_ID = cc$Customer_ID, KMeans = cl, Ward = lab_ward,
                  Ward_TwoStage = lab_2s, Complete = rep_comp$typical, Average = rep_avg$typical,
                  GMM_BIC = mc$classification, GMM_K = mc_K$classification,
                  DBSCAN = db$cluster, Grid = gr, KMeans_K4 = cl2)
write.csv(out, "cluster_output/customer_clusters.csv", row.names = FALSE)
cat("Done. Everything is in the cluster_output/ folder: results.txt, tables/, figures/, customer_clusters.csv\n")