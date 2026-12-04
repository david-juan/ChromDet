args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Expected one working-directory argument")
setwd(args[[1]])

# The C++ writer emits numerical rows without a header: retain every sample.
coordinates <- as.matrix(read.table("tmp_Wilcoxon_test_input.txt", sep = "\t",
                                    header = FALSE, strip.white = TRUE))
if (!is.numeric(coordinates) || nrow(coordinates) < 2L || ncol(coordinates) < 2L ||
    any(!is.finite(coordinates))) stop("Invalid Wilcoxon input matrix")

number_of_tests <- ncol(coordinates) - 1L
pvalues <- vapply(seq_len(number_of_tests), function(i) {
    wilcox.test(coordinates[, i], coordinates[, i + 1L], alternative = "less",
                exact = nrow(coordinates) <= 50L)$p.value
}, numeric(1))
if (any(!is.finite(pvalues))) stop("Nonfinite Wilcoxon p-value")
write.table(pvalues, file = "tmp_Wilcoxon_test_output.txt", quote = FALSE,
            row.names = FALSE, col.names = FALSE, sep = "\t")
