# Diagnostic: is the elementwise-after-Procrustes criterion valid for tied eigenspaces?
# Takes mjca's own coordinates for the tied case, rotates each tied pair at random, rounds to six significant
# digits (as the engine prints), and applies the same criterion. No engine output is involved.
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(ca, lib.loc = args[1]))
lines <- readLines(args[2]); seqs <- lines[!startsWith(lines, ">")]
m <- do.call(rbind, strsplit(seqs, ""))
df <- as.data.frame(lapply(seq_len(ncol(m)), function(p) factor(m[, p]))); names(df) <- paste0("P", seq_len(ncol(m)))
r <- mjca(df, nd = NA, lambda = "adjusted")
half_unit <- function(v, d) ifelse(v == 0, 0, 0.5 * 10^(floor(log10(abs(v))) - (d - 1)))
criterion <- function(A, B) { s <- svd(crossprod(B, A)); R <- s$u %*% t(s$v)
  max(abs(A - B %*% R) / (half_unit(A, 6) + 1e-10 * rep(apply(abs(B), 2, max), each = nrow(A)))) }
set.seed(1)
for (what in c("colpcoord", "rowpcoord")) {
  B <- r[[what]][, 1:2]
  ratios <- replicate(200, { t <- runif(1, 0, 2 * pi); Rot <- matrix(c(cos(t), sin(t), -sin(t), cos(t)), 2)
    criterion(signif(B %*% Rot, 6), B) })
  cat(sprintf("%s, first tied pair: criterion on rounded exact rotations: median %.2f, 95%% %.2f, max %.2f; share > 1: %.0f%%\n",
              what, median(ratios), quantile(ratios, 0.95), max(ratios), 100 * mean(ratios > 1)))
}

# Replacement for tied eigenspaces: compare the Gram matrix X X', which any rotation within the eigenspace leaves
# unchanged, against the exact rounding bound |(AA')_il - (TT')_il| <= sum_j |A_ij| h_lj + h_ij |A_lj| + h_ij h_lj.
gram_ratio <- function(A, B) { h <- half_unit(A, 6)
  bound <- abs(A) %*% t(h) + h %*% t(abs(A)) + h %*% t(h) + 1e-10 * max(abs(B))^2 * ncol(A)
  max(abs(tcrossprod(A) - tcrossprod(B)) / bound) }
for (what in c("colpcoord", "rowpcoord")) {
  B <- r[[what]][, 1:2]
  rot <- function() { t <- runif(1, 0, 2 * pi); matrix(c(cos(t), sin(t), -sin(t), cos(t)), 2) }
  exact <- replicate(200, gram_ratio(signif(B %*% rot(), 6), B))
  scaled <- replicate(200, gram_ratio(signif(B %*% rot() %*% diag(c(1 + 1e-4, 1)), 6), B))
  tilted <- replicate(200, { E <- B %*% rot(); E[, 1] <- E[, 1] + 1e-4 * max(abs(B)) * rnorm(nrow(B)); gram_ratio(signif(E, 6), B) })
  cat(sprintf("%s Gram test: rounded exact rotations max %.2f (fail %.0f%%); axis scaled by 1e-4: min %.1f (detected %.0f%%); 1e-4 noise: min %.1f (detected %.0f%%)\n",
              what, max(exact), 100 * mean(exact > 1), min(scaled), 100 * mean(scaled > 1), min(tilted), 100 * mean(tilted > 1)))
}
