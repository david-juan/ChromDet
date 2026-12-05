# Probe: ca 0.72 mjca(lambda = "adjusted") stops when exactly one axis is kept (case 09).
# With K0 = 1, mjca.r line 342 computes col.sc %*% diag(evd.S.null$values[1:K0]); diag() of a single value below 1
# reads it as a dimension and returns a 0 x 0 matrix, so the product is non-conformable.
# Usage: Rscript --vanilla probe_mjca_one_axis.R <ca_library> <fasta>
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(ca, lib.loc = args[1]))
lines <- readLines(args[2]); seqs <- lines[!startsWith(lines, ">")]
m <- do.call(rbind, strsplit(seqs, ""))
df <- as.data.frame(lapply(seq_len(ncol(m)), function(p) factor(m[, p], levels = sort(unique(m[, p]), method = "radix"))))
names(df) <- paste0("P", seq_len(ncol(m)))
r <- tryCatch(mjca(df, nd = NA, lambda = "adjusted"), error = function(e) e)
if (inherits(r, "error")) {
  cat("mjca(lambda = \"adjusted\"): error:", conditionMessage(r), "\n")
  cat("failing expression:", deparse(conditionCall(r)), "\n")
} else cat("mjca(lambda = \"adjusted\"): ok, nd.max =", r$nd.max, "\n")
b <- mjca(df, nd = NA, lambda = "Burt")   # Burt singular values are the indicator inertias lambda
Q <- ncol(df)
cat("indicator lambdas:", signif(b$sv, 6), "| 1/Q =", 1 / Q, "| axes with lambda >= 1/Q:", sum(b$sv >= 1 / Q), "\n")
cat("dim(diag(0.3)):", dim(diag(0.3)), "\n")
