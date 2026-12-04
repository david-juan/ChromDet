# Diagnostic: which coordinate entries exceed the pure printing bound (no slack), and how large are they?
# Reports each such entry relative to the largest absolute coordinate on its axis (simple axes) or block (tied).
args <- commandArgs(trailingOnly = TRUE)   # ca_lib inputs_dir runs_dir case...
suppressPackageStartupMessages(library(ca, lib.loc = args[1]))
half_unit <- function(v, d) ifelse(v == 0, 0, 0.5 * 10^(floor(log10(abs(v))) - (d - 1)))
for (case in args[-(1:3)]) {
  lines <- readLines(file.path(args[2], paste0(case, ".fa"))); nm <- sub(">", "", lines[startsWith(lines, ">")])
  m <- do.call(rbind, strsplit(lines[!startsWith(lines, ">")], ""))
  df <- as.data.frame(lapply(seq_len(ncol(m)), function(p) factor(m[, p], levels = sort(unique(m[, p]), method = "radix"))))
  names(df) <- paste0("P", seq_len(ncol(m))); Q <- ncol(df)
  r <- mjca(df, nd = NA, lambda = "adjusted"); k <- r$nd.max; adj <- r$sv^2; lam <- 1 / Q + (Q - 1) / Q * sqrt(adj)
  rep_ <- readLines(file.path(args[3], paste0(case, ".s3")))
  coords <- function(tag) { p <- strsplit(rep_[startsWith(rep_, paste0(tag, ":\t"))], "\t")
    x <- do.call(rbind, lapply(p, function(z) as.numeric(z[-(1:2)]))); rownames(x) <- vapply(p, `[`, "", 2); x }
  Xe <- coords("SeqCoord")[nm, 1:k, drop = FALSE]; Xm <- r$rowpcoord[, 1:k, drop = FALSE] %*% diag(sqrt(adj / lam), k)
  Ce <- coords("ResCoord"); rownames(Ce) <- sub("^([0-9]+)/(.*)$", "P\\1:\\2", rownames(Ce)); Ce <- Ce[r$levelnames, 1:k, drop = FALSE]
  Cm <- r$colpcoord[, 1:k, drop = FALSE]
  cluster <- cumsum(c(1, -diff(lam) / lam[1] >= 1e-6))
  for (obj in list(list("rows", Xe, Xm), list("columns", Ce, Cm))) {
    E <- obj[[2]]; M <- obj[[3]]; worst <- NULL
    for (g in unique(cluster)) { idx <- which(cluster == g); A <- E[, idx, drop = FALSE]; B <- M[, idx, drop = FALSE]
      if (length(idx) == 1) { B <- B * sign(sum(A * B)); dev <- abs(A - B); h <- half_unit(A, 6); scale <- max(abs(B))
        bad <- which(dev > h); if (length(bad)) worst <- rbind(worst, data.frame(axes = paste(idx, collapse = ","),
          engine_rel = max(abs(A[bad])) / scale, ca_rel = max(abs(B[bad])) / scale, excess_rel = max(dev[bad] - h[bad]) / scale))
      } else { h <- half_unit(A, 6); G <- abs(tcrossprod(A) - tcrossprod(B)); bound <- abs(A) %*% t(h) + h %*% t(abs(A)) + h %*% t(h)
        scale <- max(abs(tcrossprod(B))); bad <- which(G > bound); if (length(bad)) worst <- rbind(worst, data.frame(axes = paste(idx, collapse = ","),
          engine_rel = max(abs(tcrossprod(A))[bad]) / scale, ca_rel = max(abs(tcrossprod(B))[bad]) / scale, excess_rel = max(G[bad] - bound[bad]) / scale)) } }
    cat(case, obj[[1]], if (is.null(worst)) ": none beyond the printing bound\n" else ":\n"); if (!is.null(worst)) print(worst, digits = 3, row.names = FALSE)
  }
}
