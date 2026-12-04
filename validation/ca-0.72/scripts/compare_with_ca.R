# Compare S3det -G reference with ca::mjca(lambda = "adjusted") on identical inputs.
#
# Both implementations read the same FASTA alignment. S3det codes it into an indicator matrix, which it
# dumps; R turns it into one factor per position (levels: the states present) and mjca builds its own
# indicator and Burt matrices, returned with reti = TRUE. The script checks that the two indicator
# matrices are identical before comparing any result.
#
# Usage: Rscript --vanilla compare_with_ca.R <ca_library> <engine_exe> <inputs_dir> <work_dir> <results_tsv>
# NO_SLACK=1 in the environment sets every slack term to 0 (printing bounds only). See ../README.md.

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5)
ca_lib <- args[1]; engine <- args[2]; inputs <- args[3]; workdir <- args[4]; results_tsv <- args[5]
suppressPackageStartupMessages(library(ca, lib.loc = ca_lib))
stopifnot(as.character(packageVersion("ca", lib.loc = ca_lib)) == "0.72")
dir.create(workdir, showWarnings = FALSE, recursive = TRUE)

## Tolerances, fixed before any comparison was run. The engine prints shares and coordinates with six
## significant digits and the adjusted total with ten; a printed value differs from the computed one by at
## most half a unit in its last significant digit. The slack terms allow for two different double-precision
## eigensolvers (Newmat in S3det, LAPACK in R) and are far below the printing bounds; they are not tuned.
DIGITS_PRINTED <- 6      # shares and coordinates
DIGITS_TOTAL   <- 10     # adjusted total inertia
SLACK_INERTIA  <- 1e-12  # absolute; inertias and the total are at most 1
SLACK_SHARE    <- 1e-10  # absolute, in percentage points
SLACK_COORD    <- 1e-10  # relative to the largest absolute coordinate on the axis
TIE_GAP        <- 1e-6   # consecutive lambdas closer than this, relative to lambda_1, form one tied eigenspace
# Transparency check: NO_SLACK=1 sets every slack term to 0, leaving the printing bounds alone.
if (Sys.getenv("NO_SLACK") == "1") { SLACK_INERTIA <- 0; SLACK_SHARE <- 0; SLACK_COORD <- 0 }

half_unit <- function(v, digits) ifelse(v == 0, 0, 0.5 * 10^(floor(log10(abs(v))) - (digits - 1)))

read_fasta <- function(path) {
  lines <- readLines(path)
  starts <- grep("^>", lines)
  seqs <- vapply(seq_along(starts), function(k) {
    end <- if (k < length(starts)) starts[k + 1] - 1 else length(lines)
    paste(lines[(starts[k] + 1):end], collapse = "")
  }, "")
  list(names = sub("^>", "", lines[starts]), seqs = seqs)
}

# One factor per position; the levels are the states present, in C-locale order.
as_factors <- function(aln) {
  m <- do.call(rbind, strsplit(aln$seqs, ""))
  df <- as.data.frame(lapply(seq_len(ncol(m)), function(p)
    factor(m[, p], levels = sort(unique(m[, p]), method = "radix"))))
  names(df) <- paste0("P", seq_len(ncol(m)))
  rownames(df) <- aln$names
  df
}

grab <- function(report, pattern) {
  hit <- regmatches(report, regexec(pattern, report))
  hit <- Filter(length, hit)
  if (length(hit)) hit[[1]][2] else NA_character_
}

# SeqCoord / ResCoord lines: tag, label, then up to ten axes. Keeps the printed strings for the bounds.
parse_coords <- function(report, tag) {
  parts <- strsplit(report[startsWith(report, paste0(tag, ":\t"))], "\t")
  values <- do.call(rbind, lapply(parts, function(x) as.numeric(x[-(1:2)])))
  rownames(values) <- vapply(parts, `[`, "", 2)
  values
}

# Coordinates are determined only up to the sign of each simple eigenvector and up to rotation within a tied
# eigenspace. Simple axes: elementwise comparison after aligning the sign, with the printing bound.
# Tied axes: the Gram matrix X X' of the block, which no rotation within the eigenspace changes, against its
# exact printing bound |(AA')_il - (TT')_il| <= sum_j |A_ij| h_lj + h_ij |A_lj| + h_ij h_lj.
# (An elementwise test after fitting the rotation by Procrustes was tried first and is invalid for tied axes:
# the fitted rotation inherits the rounding of the large entries, and rounded exact rotations of mjca's own
# coordinates failed it in 46-67% of trials; see diagnose_tied_criterion.R. Its value is reported, not used.)
compare_coords <- function(E, M, cluster, weights) {
  ratio <- 0; procrustes_tied <- NA; sin_max <- 0; sin_bound_ratio <- 0
  for (g in unique(cluster)) {
    idx <- which(cluster == g)
    A <- E[, idx, drop = FALSE]; B <- M[, idx, drop = FALSE]
    s <- svd(crossprod(B, A)); R <- s$u %*% t(s$v)            # a sign when the axis is simple
    tol <- half_unit(A, DIGITS_PRINTED) + SLACK_COORD * rep(apply(abs(B), 2, max), each = nrow(A))
    elementwise <- max(abs(A - B %*% R) / tol)
    if (length(idx) == 1) {
      ratio <- max(ratio, elementwise)
    } else {
      h <- half_unit(A, DIGITS_PRINTED)
      bound <- abs(A) %*% t(h) + h %*% t(abs(A)) + h %*% t(h) + SLACK_COORD * max(abs(B))^2 * length(idx)
      ratio <- max(ratio, abs(tcrossprod(A) - tcrossprod(B)) / bound)
      procrustes_tied <- max(procrustes_tied, elementwise, na.rm = TRUE)
    }
    # Largest principal angle between the two subspaces, in the weighted metric of the objects.
    w <- sqrt(weights)
    qa <- qr.Q(qr(w * A)); qb <- qr.Q(qr(w * B))
    cosines <- svd(crossprod(qa, qb))$d
    sin_theta <- sqrt(max(0, 1 - min(cosines)^2))
    # Perturbation bound from printing alone (Wedin): ||rounding||_F / smallest singular value.
    sin_bound <- sqrt(sum((w * half_unit(A, DIGITS_PRINTED))^2)) / min(svd(w * A)$d) + 1e-9
    sin_max <- max(sin_max, sin_theta); sin_bound_ratio <- max(sin_bound_ratio, sin_theta / sin_bound)
  }
  c(ratio = ratio, procrustes_tied = procrustes_tied, sin = sin_max, sin_ratio = sin_bound_ratio)
}

compare_case <- function(fa) {
  case <- sub("\\.fa$", "", basename(fa))
  aln <- read_fasta(fa); df <- as_factors(aln)
  N <- nrow(df); Q <- ncol(df)

  ## ca::mjca, all kept dimensions
  m <- mjca(df, nd = NA, lambda = "adjusted", reti = TRUE)
  J <- sum(m$levels.n)
  nd <- m$nd.max
  adj_m <- m$sv[seq_len(nd)]^2
  lam_m <- 1 / Q + (Q - 1) / Q * sqrt(adj_m)        # inverts the adjustment; valid because lambda >= 1/Q
  share_m <- 100 * m$inertia.e[seq_len(nd)]
  k <- min(nd, 10)                                   # the engine prints at most ten axes

  ## S3det, all kept axes selected so that every share is printed
  out <- file.path(workdir, paste0(case, ".s3"))
  # -v (needed for coordinates) also prints cluster coordinates through a pre-existing out-of-bounds read
  # when fewer than ten axes exist (S3det_v2.4.cpp:1253 at 5f6a26f), which occasionally kills the process
  # with a signal. Such runs are retried, up to three attempts, and every attempt is recorded.
  statuses <- integer(0)
  repeat {
    status <- system2(engine, c("-i", fa, "-o", out, "-v", "-x", k, "-s", "0", "-G", "reference"),
                      stdout = file.path(workdir, paste0(case, ".stdout")),
                      stderr = file.path(workdir, paste0(case, ".stderr")))
    statuses <- c(statuses, status)
    if (status <= 128 || length(statuses) == 3) break
  }
  if (status != 0) stop("engine exited with status ", paste(statuses, collapse = ","))
  report <- readLines(out)
  N_e <- as.integer(grab(report, "^UI: Final number of sequences after removing outliers: (\\d+)"))
  Q_e <- as.integer(grab(report, "^UI: Final number of positions after removing gappy columns: (\\d+)"))
  J_e <- as.integer(grab(report, "^II: Final number of columns in the disjunctive matrix: (\\d+)"))
  total_e <- as.numeric(grab(report, "^UI: Adjusted total inertia: (\\S+)"))
  share_lines <- regmatches(report, regexec("^UI: Percentage of variance explained by the axis (\\d+)  \\(selected\\): (\\S+) %", report))
  share_lines <- Filter(length, share_lines)
  share_e <- setNames(as.numeric(vapply(share_lines, `[`, "", 3)), vapply(share_lines, `[`, "", 2))[as.character(seq_len(k))]
  X_e <- parse_coords(report, "SeqCoord")
  C_e <- parse_coords(report, "ResCoord")
  rownames(C_e) <- sub("^([0-9]+)/(.*)$", "P\\1:\\2", rownames(C_e))
  nd_e <- ncol(X_e)

  ## Identical inputs: the engine's dumped indicator matrix against mjca's, and Burt matrices
  dump <- strsplit(readLines(paste0(out, ".disjunctive.txt")), "\t")
  labels <- sub("^([0-9]+)/(.*)$", "P\\1:\\2", dump[[1]][dump[[1]] != ""])
  Z_e <- do.call(rbind, lapply(dump[-1], function(x) as.numeric(x[-1])))
  dimnames(Z_e) <- list(vapply(dump[-1], `[`, "", 1), labels)
  Z_m <- m$indmat
  same_categories <- setequal(colnames(Z_e), colnames(Z_m)) && ncol(Z_e) == ncol(Z_m)
  same_indicator <- same_categories && identical(rownames(Z_e), aln$names) &&
    all(Z_e[aln$names, colnames(Z_m)] == Z_m)
  same_burt <- same_categories && all(crossprod(Z_e[, rownames(m$Burt)]) == m$Burt)
  inputs_identical <- same_indicator && same_burt && N_e == N && Q_e == Q && J_e == J

  ## Inertias: kept axes, total, shares, adjusted inertias (share x total, from the printed values)
  axes_ok <- if (nd <= 10) nd_e == nd else nd_e == 10
  total_ratio <- abs(total_e - m$inertia.t) / (half_unit(total_e, DIGITS_TOTAL) + SLACK_INERTIA)
  share_ratio <- max(abs(share_e - share_m[1:k]) / (half_unit(share_e, DIGITS_PRINTED) + SLACK_SHARE))
  adj_e <- share_e / 100 * total_e
  adj_bound <- half_unit(share_e, DIGITS_PRINTED) / 100 * total_e + share_e / 100 * half_unit(total_e, DIGITS_TOTAL) +
    half_unit(share_e, DIGITS_PRINTED) / 100 * half_unit(total_e, DIGITS_TOTAL) + SLACK_INERTIA
  adj_ratio <- max(abs(adj_e - adj_m[1:k]) / adj_bound)
  # Second route: an axis's adjusted inertia is the mean squared engine row coordinate.
  h <- half_unit(X_e[aln$names, 1:k, drop = FALSE], DIGITS_PRINTED)
  adj_rows <- colMeans(X_e[aln$names, 1:k, drop = FALSE]^2)
  adj_rows_bound <- colMeans(2 * abs(X_e[aln$names, 1:k, drop = FALSE]) * h + h^2) + SLACK_INERTIA
  adj_rows_ratio <- max(abs(adj_rows - adj_m[1:k]) / adj_rows_bound)

  ## Coordinates, compared separately. Conventions in adjusted mode (mjca 0.72 source, lines 333-347):
  ## colpcoord = column standard coordinates x sqrt(adjusted inertia), as S3det;
  ## rowpcoord = (Z/Q) colcoord = row standard coordinates x sqrt(lambda), whereas S3det scales rows by
  ## sqrt(adjusted inertia). mjca rows are therefore rescaled by sqrt(adjusted / lambda) per axis.
  conv_rows <- max(abs(colMeans(m$rowpcoord[, 1:k, drop = FALSE]^2) / lam_m[1:k] - 1))
  conv_cols <- max(abs(colSums(m$colmass * m$colpcoord[, 1:k, drop = FALSE]^2) / adj_m[1:k] - 1))
  cluster <- cumsum(c(1, -diff(lam_m[1:k]) / lam_m[1] >= TIE_GAP))
  X_m <- m$rowpcoord[, 1:k, drop = FALSE] %*% diag(sqrt(adj_m[1:k] / lam_m[1:k]), k)
  rows <- compare_coords(X_e[aln$names, 1:k, drop = FALSE], X_m, cluster, rep(1 / N, N))
  cols <- compare_coords(C_e[m$levelnames, 1:k, drop = FALSE], m$colpcoord[, 1:k, drop = FALSE],
                         cluster, m$colmass)

  data.frame(case = case, engine_exit_statuses = paste(statuses, collapse = ","),
             N = N, Q = Q, J = J, inputs_identical = inputs_identical,
             axes_ca = nd, axes_ca_coords = ncol(m$colpcoord), axes_engine = nd_e, axes_ok = axes_ok,
             tied_axes = sum(duplicated(cluster) | duplicated(cluster, fromLast = TRUE)),
             lambda = paste(signif(lam_m, 4), collapse = " "), inverse_Q = signif(1 / Q, 4),
             total_ca = sprintf("%.12g", m$inertia.t), total_engine = sprintf("%.10g", total_e),
             total_ratio = total_ratio, share_ratio = share_ratio, adj_ratio = adj_ratio,
             adj_rows_ratio = adj_rows_ratio, shares_sum_ca = sum(share_m),
             convention_rows_relerr = conv_rows, convention_cols_relerr = conv_cols,
             rows_ratio = rows[["ratio"]], rows_sin = rows[["sin"]], rows_sin_ratio = rows[["sin_ratio"]],
             cols_ratio = cols[["ratio"]], cols_sin = cols[["sin"]], cols_sin_ratio = cols[["sin_ratio"]],
             rows_procrustes_tied_info = rows[["procrustes_tied"]], cols_procrustes_tied_info = cols[["procrustes_tied"]],
             error = "")
}

files <- sort(list.files(inputs, pattern = "\\.fa$", full.names = TRUE))
# Cases that cannot be compared (an error in mjca, or an engine that failed three times) stay in the table
# with their error message.
rows <- lapply(files, function(fa) tryCatch(compare_case(fa), error = function(e)
  data.frame(case = sub("\\.fa$", "", basename(fa)), error = conditionMessage(e))))
columns <- unique(unlist(lapply(rows, names)))
results <- do.call(rbind, lapply(rows, function(r) { r[setdiff(columns, names(r))] <- NA; r[columns] }))

ratios <- c("total_ratio", "share_ratio", "adj_ratio", "adj_rows_ratio", "rows_ratio", "cols_ratio",
            "rows_sin_ratio", "cols_sin_ratio")
compared <- results$error == ""
results$numerical_pass <- ifelse(compared, results$inputs_identical & results$axes_ok &
                                   apply(results[ratios] <= 1, 1, all), NA)
# Every non-zero engine exit status counts, including runs that a retry later completed: a retried crash
# is an execution failure even when the numbers of the final attempt agree.
results$execution_failures <- vapply(strsplit(as.character(results$engine_exit_statuses), ","),
                                     function(s) if (all(is.na(s))) NA_integer_ else sum(as.integer(s) != 0), 0L)
write.table(results, results_tsv, sep = "\t", quote = FALSE, row.names = FALSE, na = "")

ok <- results[compared, ]
print(ok[c("case", "engine_exit_statuses", "N", "Q", "J", "inputs_identical", "axes_ca", "axes_engine",
           "tied_axes", ratios, "numerical_pass")], digits = 3, row.names = FALSE)
print(ok[c("case", "shares_sum_ca", "convention_rows_relerr", "convention_cols_relerr", "rows_sin", "cols_sin",
           "rows_procrustes_tied_info", "cols_procrustes_tied_info")], digits = 3, row.names = FALSE)
cat("\nCompared cases:", sum(compared), "of", nrow(results), "\n")
cat("Agreement within the declared bounds in every compared case:", all(ok$numerical_pass), "\n")
cat("Engine execution failures (non-zero exit statuses, retried runs included):",
    sum(results$execution_failures, na.rm = TRUE), "\n")
if (any(results$execution_failures > 0, na.rm = TRUE))
  print(results[which(results$execution_failures > 0), c("case", "engine_exit_statuses")], row.names = FALSE)
if (any(!compared)) { cat("Not compared:\n"); print(results[!compared, c("case", "error")], row.names = FALSE) }
cat("R:", R.version.string, "|", R.version$platform, "\n")
si <- sessionInfo(); cat("BLAS:", si$BLAS, "\nLAPACK:", si$LAPACK, "\n")
cat("ca:", as.character(packageVersion("ca", lib.loc = ca_lib)), "from", find.package("ca", lib.loc = ca_lib), "\n")
