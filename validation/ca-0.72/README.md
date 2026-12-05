# Comparison of S3det `-G reference` with `ca` 0.72

This directory compares the engine's `-G reference` mode (commit `5f6a26f`) with
`mjca(lambda = "adjusted")` in the unmodified R package `ca` 0.72, on identical inputs. The outcome is in
`RESULTS.md`; every run, including failed runs and engine crashes, is in `execution_log.md`.

## Contents

| Path | What |
|---|---|
| `RESULTS.md` | Outcome, per-case table, issues and limits |
| `execution_log.md` | All runs in order: script error, initial criterion failure, engine crashes, sanitizer findings |
| `results.tsv`, `results_console.txt` | Recorded comparison (declared tolerances) and its console output |
| `results_noslack.tsv`, `results_noslack_console.txt` | Same with every slack term set to 0 (printing bounds only) |
| `diagnostics_console.txt` | Output of the three diagnostic scripts |
| `inputs/`, `inputs.sha256` | The eleven FASTA alignments (15 KB in total) and their SHA-256 hashes |
| `scripts/make_inputs.py` | Writes `inputs/` deterministically |
| `scripts/compare_with_ca.R` | The comparison |
| `scripts/diagnose_tied_criterion.R` | Shows why elementwise comparison after a fitted rotation is invalid for tied axes, and that the Gram-matrix test is sound and sensitive |
| `scripts/diagnose_zero_entries.R` | Lists coordinate entries beyond the pure printing bound (no slack) |
| `scripts/probe_mjca_one_axis.R` | Reproduces the `mjca` 0.72 failure when one axis is retained |
| `integrated-c599637/` | The same comparison repeated on the engine of `methods-greenacre-integrated` (the merged correctness baseline `97eadb7` with both methods commits): outputs and a short record |

Not included: the installed `ca` library, the engine binary and the engine's outputs (`.s3` reports and
indicator dumps), all of which the commands below recreate.

## Package

| Item | Value |
|---|---|
| Package | `ca` 0.72; CRAN publication 2026-09-13; `NeedsCompilation: no`; depends only on R (>= 3.0.0) |
| Source | https://cran.r-project.org/src/contrib/ca_0.72.tar.gz |
| Size | 49,454 bytes |
| SHA-256 | `9c3b6abf177d557df8c18316194f95a1e5456259a6d95a460ea052125cd3b153` |
| MD5 | `edb6a588903e1c0d1f703ee5de630ffc`, equal to the `MD5sum` of the CRAN `PACKAGES` index entry |

The archive was installed into a private library; the system R library and the repository were not changed.

```sh
mkdir -p "$WORK/download" "$WORK/rlib"
curl -sS --fail -o "$WORK/download/ca_0.72.tar.gz" https://cran.r-project.org/src/contrib/ca_0.72.tar.gz
shasum -a 256 "$WORK/download/ca_0.72.tar.gz"     # must print the SHA-256 above
R_LIBS_USER= R_LIBS= R CMD INSTALL --no-docs --no-html --library="$WORK/rlib" "$WORK/download/ca_0.72.tar.gz"
```

## Environment of the recorded runs

| Item | Value |
|---|---|
| Host | macOS 26.6.2, arm64 |
| R | 4.2.1 (2022-06-23), `x86_64-apple-darwin17.0` (x86-64 build under Rosetta 2); reference BLAS and LAPACK (`libRblas.0.dylib`, `libRlapack.dylib`) |
| Python | 3, standard library only (`make_inputs.py`) |
| Engine | `S3det_v2.4.exe` built with `make -j8` from sources identical to `5f6a26f`; Apple clang 21.0.0, arm64, `-O2`; SHA-256 of the binary used `4171fdf174978099e479955315f07d10ebdf96381c8d86ad9bdb0b1c97a125cb` |

Linux was not tested.

## Commands

From this directory, with `$WORK` a temporary directory holding the private library, and `$ENGINE` the engine
built from `5f6a26f` (`S3Det_modified/S3det_v2.4.exe`):

```sh
python3 -I scripts/make_inputs.py inputs && (cd inputs && shasum -a 256 -c ../inputs.sha256)
export LANGUAGE=en R_LIBS_USER= R_LIBS=
cd scripts
Rscript --vanilla compare_with_ca.R "$WORK/rlib" "$ENGINE" ../inputs "$WORK/runs" ../results.tsv > ../results_console.txt 2>&1
NO_SLACK=1 Rscript --vanilla compare_with_ca.R "$WORK/rlib" "$ENGINE" ../inputs "$WORK/runs_noslack" ../results_noslack.tsv > ../results_noslack_console.txt 2>&1
Rscript --vanilla diagnose_tied_criterion.R "$WORK/rlib" ../inputs/03_ties_N9_Q15.fa
Rscript --vanilla diagnose_zero_entries.R "$WORK/rlib" ../inputs "$WORK/runs_noslack" 02_small_N12_Q4 03_ties_N9_Q15
Rscript --vanilla probe_mjca_one_axis.R "$WORK/rlib" ../inputs/09_synthetic_N30_Q4_S2.fa
```

The engine runs with `-v -x k -s 0 -G reference`, where `k` is the number of axes `mjca` retains (at most ten,
the most the engine prints), so that every share and coordinate is printed; `-s 0` disables the identity-based
outlier filter so both implementations see every sample. The engine reads `conf.h` beside its executable.

## Tolerances

Declared before the first run and not changed afterwards (`compare_with_ca.R`, top). The engine prints shares
and coordinates with six significant digits and the adjusted total with ten; a printed value differs from the
computed one by at most h(v), half a unit in its last significant digit. Each comparison reports
ratio = |S3det - ca| / bound and passes if the ratio is at most 1.

| Quantity | Bound |
|---|---|
| Retained axes | exact equality |
| Adjusted total T | h10(T) + 1e-12 |
| Shares s (%) | h6(s) + 1e-10 |
| Adjusted inertias = s x T / 100 | h6(s) T/100 + s h10(T)/100 + h6(s) h10(T)/100 + 1e-12 |
| Adjusted inertias from rows (mean squared row coordinate) | mean(2 abs(x) h6(x) + h6(x)^2) + 1e-12 |
| Coordinates, simple axes (after sign alignment) | h6(x) + 1e-10 max abs(axis) |
| Coordinates, tied axes (Gram matrix A A' of the block) | sum_j (abs(A_ij) h_lj + h_ij abs(A_lj) + h_ij h_lj) + 1e-10 max abs(block)^2 k |
| Largest principal angle per eigenspace | sin(theta) <= norm_F(weighted rounding) / smallest singular value + 1e-9 |

Axes whose lambdas differ by less than 1e-6 lambda_1 form one tied eigenspace. The slack terms (1e-12 for
inertias, 1e-10 for shares and coordinates) allow for two double-precision eigensolvers (Newmat in S3det,
LAPACK in R); `NO_SLACK=1` shows what remains without them. The first criterion for tied axes (elementwise
after a fitted rotation) failed on case 03 and was replaced because it is invalid for tied axes, not because
the bound was too strict; see `execution_log.md`, run 2.

## Retry policy

Under `-v` the engine has a pre-existing out-of-bounds read (`RESULTS.md`, issue 2) that occasionally kills it
with a signal. A run killed by a signal (exit status above 128) is retried, up to three attempts in all; any
other non-zero status is not retried. Every attempt's exit status is kept in `engine_exit_statuses` (for example
`138,0`), and `execution_failures` counts the non-zero ones. A retried crash remains an execution failure even
when the final attempt's numbers agree; the summary reports execution failures separately from numerical
agreement. The recorded runs needed no retry.
