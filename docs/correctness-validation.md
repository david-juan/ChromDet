# ChromDet correctness corrections

Date: December 3, 2026.

These changes address defects in the existing implementation. The pre-existing
uncommitted dependency directories and Finder metadata were preserved. Extracted
dependencies and local build products are now ignored by Git; their tracked source
archives remain available.

## Behavior and evidence

| Correction | Independent check |
| --- | --- |
| Preserve half-open interval endpoints and the final record | Manufactured intervals have exactly known coordinates; FASTA columns agree with retained intervals. |
| Merge only contiguous intervals | Equal patterns separated by an uncovered gap remain separate. |
| Honor `-h T/F` | The same chr1/chrX fixture is analyzed under both settings; the master script is also exercised. |
| Propagate external-tool failures | Missing input, failing bedtools intersection, and failing engine all return nonzero; preprocessing failure stops the master before engine execution. |
| Correct CDR schema and sample identity | A controlled engine response changes sample order; named output columns retain the corresponding original collapsed states. |
| Retain every sample in Wilcoxon input | R results match a reference calculation using all rows and differ from the calculation omitting the first row. |
| Isolate and validate Wilcoxon subprocess results | Four concurrent calls have independent workspaces; failed R, short/extra output, invalid numbers, and stale shared output cannot supply a result. A real C++–R round trip agrees with a separate R calculation. |
| Replace invalid gap-character buffer | Engine source uses an initialized string instead of writing beyond a one-byte array; the compiled engine completes its bundled protein example. |
| Cap the axis budget and coordinate output at the available dimensions | A manufactured nine-sample pipeline completes automatic axis selection and recovers its three planted groups. A 2,000-region subset of the supplied chromatin example also completes. |
| Repair three boolean-output assignments in subset.C | The library compiles; numerical division and error outputs, plus invalid-bound iterator paths, are exercised through the public functions. |

The tests are in `tests/test_regressions.py`. Temporary mutants independently
reintroduced the endpoint, terminal-record, gap-merging, chromosome-comparison,
and skipped-sample defects. Each corresponding regression test failed. Mutants
were created outside the repository and never applied to the working tree.

## Local validation

- Fifteen regression tests passed without skips when `CHROMDET_ENGINE` was set
  to the isolated built-engine directory. Without that setting, the complete
  synthetic engine integration test is explicitly skipped.
- All three Perl scripts passed `perl -c`.
- The S3det engine compiled using Apple Clang 21.0.0 on arm64 macOS.
- External tools: bedtools 2.31.0 and R 4.2.1.
- The bundled 43-sequence protein example completed successfully with the real R
  subprocess: two axes, three groups, and 11 determinant positions. These counts
  document this run, rather than define a universal stochastic-output oracle.
- The complete manufactured nine-sample BED-to-CDR pipeline recovered the three
  planted groups, with finite sample coordinates and consistent output columns.
- Preprocessing the full supplied nine-sample chromatin example yielded 368,595
  informative regions. Independent checks confirmed valid nonoverlapping
  half-open coordinates, nine aligned sample identities, a one-to-one mapping
  between retained regions and FASTA columns, and consistent state encoding.
- The full-size engine run exceeded the 300-second limit before reporting
  alignment-loading completion. It is not certified as an end-to-end pass.
- A bounded subset containing the first 2,000 retained regions completed the real
  engine and output parser: nine samples, one selected axis, two groups, and 151
  CDRs. Both output tables had consistent column counts; the CDR table had 13
  columns. This subset is a smoke test, not a representative biological analysis.

The isolated engine build used the already extracted dependency sources and
Newmat/cluster static libraries. From `S3Det_modified`, the equivalent command is:

```sh
g++ -std=c++11 -O1 -I./Newmat10D -I./Subset_library -I./boost_1_64_0 \
  S3det_v2.4.cpp Subset_library/subset.C \
  boost_1_64_0/libs/regex/src/*.cpp \
  Newmat10D/libnewmat.a cluster-1.49/src/libcluster.a \
  -o S3det_v2.4.exe
```

This validates the engine source and supplied libraries; it does not certify the
legacy Makefile's complete archive-extraction/Boost-bootstrap installation path.
No generated binary or example output is added to the repository.

## Interpretation and limits

Corrected coordinates, retained regions, and Wilcoxon sample inclusion can change
previous results. Historical outputs are preserved as supplied examples, not
updated to serve as a reference for correctness. CDR tables deliberately adopt a
consistent tabular schema: genomic coordinates, cluster split, then one collapsed
state column per sample.

This is a bounded correctness patch. It does not validate scientific inference
against an external biological truth set or redesign the grid/intersection
strategy. In particular, chromosome naming, shared genome assembly, coverage, and
segmentation compatibility remain input assumptions. Clustering remains
stochastic; these changes do not introduce a reproducible seed interface. The
full legacy C++ code has not been exhaustively audited for memory errors.
The bounded integration run exposed an additional small-sample defect: a fixed
budget of ten axes exceeded the available dimensions. The budget and verbose
coordinate output are now bounded by the actual matrix dimensions. No broader
axis-selection or clustering-method redesign is included.

## Fail-safe changes (December 4, 2026)

An external review confirmed three silent-failure paths and found a fourth; a
follow-up review asked for stricter validation and safe publication of results.
After these changes, a failed run of `S3det_interface.pl` exits with a nonzero
status and publishes no new chromatin-space or CDR table. Tables from an earlier
run with the same names are renamed with a `.stale` suffix, never deleted.
`run_S3det_analysis.pl` does the same when preprocessing fails. The raw S3det
output (`.s3`) and the preprocessing files are still written directly, so they can
come from a failed run.

| Correction | Independent check |
| --- | --- |
| The engine returns nonzero after any exception. Automatic axis selection stops with guidance when fewer than three axes are available or when no axis is selected. | Real-engine tests: two-axis and one-axis fixtures fail with a message naming `-x`, not R. With `-x 2`, the two-axis fixture recovers its three planted groups. Before the change, the two-axis fixture exited 0 after a Newmat index error, and the one-axis fixture reported an R failure. |
| `S3det_interface.pl` validates the engine report before opening either table: completion markers; selected axes; finite variance values between 0 and 100; finite coordinates for every indexed sample; a reported group count equal to the number of assigned groups, numbered from 1; an alignment length equal to the number of indexed regions; and, for every CDR, a valid position and one state per sample. | Stub-engine tests for truncated output, a missing axis count, a missing cluster, insufficient group diversity, `nan`, text, `inf` and out-of-range values, a wrong group count or label, CDR positions outside the index, a wrong state count and a wrong alignment length. |
| Samples removed by the engine's identity filter stop the run and are named. | Stub-engine and real-engine tests. The previous parser wrote tables describing different sample sets and exited 0. |
| Line endings are removed before chromatin-space rows are built. | A stub test places the selected coordinate at the end of its line; the previous parser split each row in two. A real run with `-s 0 -x 6` wrote 8 lines of 8 fields. |
| Both tables are written to temporary files in the run directory and renamed into place only after both are complete. On failure, earlier tables are renamed to `.stale`, `.stale.2` and so on. | A stub test runs a success, an engine failure, a second success and a validation failure: earlier tables are retired unchanged, no new `.stale` file appears after a success, older `.stale` copies are kept, and no temporary file remains. A master-script test retires an earlier table when preprocessing fails. |

Twenty-three regression tests passed with `CHROMDET_ENGINE` set. Wrapper tests
were checked against deliberately broken copies of `S3det_interface.pl`. With the
H1–H4 parser removed, all six H1, H3 and H4 cases failed. Disabling the number
checks failed the `nan` and text coordinate cases and the failed-rerun test, which
uses an invalid coordinate; `inf` and out-of-range variances were still caught by
the range check. Disabling the group checks failed only the two group cases, and
disabling stale renaming failed only the failed-rerun test.

Open issue found during this work: the engine's per-axis variance lines, and the
`PC` headers derived from them, report cumulative rather than per-axis percentages
(for example, `PC1 (58.8%)`, `PC2 (99.7%)`). It is corrected in the next section.

## Per-axis variance labels (December 4, 2026)

The engine printed each selected axis's "percentage of variance explained" as a
running total over axes 1 to *k*. The chromatin-space headers inherited it. On the
nine-sample regression fixture run with `-x 3`, the previous engine labeled the
axes 89.96%, 98.55% and 98.99%; the corrected engine prints 89.96%, 8.59% and
0.44%, which add up to the reported 98.99% for the selected axes. Tables produced
before this change carry running totals in their `PC` headers.

| Correction | Independent check |
| --- | --- |
| Both engine branches print each axis's own share. The supervised listing of unselected axes stops at the last available axis instead of assuming ten. | Real-engine test, unsupervised and supervised: shares never increase from one axis to the next and add up to the reported total (100% when every axis is listed). The previous engine fails this test. |
| `S3det_interface.pl` stops when the selected per-axis shares do not add up to the reported total for the selected axes (tolerance 0.001 × (number of selected axes + 1) percentage points). | Stub test: shares of 60% and 40% are published as `PC1 (60%)` and `PC2 (40%)`; running values of 60% and 100% are rejected. The previous wrapper accepted them. |

Twenty-five regression tests passed with `CHROMDET_ENGINE` set.

What the percentages measure (observation, not changed): each share is a fraction
of the summed adjusted inertia of the retained axes. The adjustment
(`S3det_v2.4.h:804`) subtracts `1/number_of_positions` in integer arithmetic, which
is 0 for alignments longer than one column, so it reduces to (Q/(Q - 1))^2 times the
squared principal inertia. Axes are retained when the square root of their
principal inertia is at least 1/Q, whereas the Benzecri and Greenacre rule keeps
inertias above 1/Q. Their numerical effect has not been quantified. Although 1/Q
is small for large alignments, relative effects can remain substantial for weak
axes near the threshold, and the retention rule can affect the normalization
denominator. These methodological corrections are kept separate from this
reporting fix.

## Temporary files and Wilcoxon diagnostics (December 4, 2026)

`TMPDIR`, when set, takes precedence over `tmp_directory` in `conf.h`. Failures of
the Wilcoxon step now name the failed operation (temporary directory, input file,
R start-up, R exit status, or R output) instead of a generic request to check the R
installation.

Tests: a missing `TMPDIR` directory makes the engine fail with that path in its
message, even though `conf.h` names a writable default; a writable `TMPDIR` is used
and left without workspace files. Unit-level tests check the message for each
failed operation. Twenty-seven regression tests passed with the stock `conf.h`
(`/tmp/`) in a sandbox where only `TMPDIR` was writable.

## Portable build (December 4, 2026)

`make` compiles the bundled Newmat, Cluster and Boost.Regex sources into `build/`.
It no longer bootstraps Boost, builds the Perl Cluster module or links GCC-specific
static runtime libraries. From a clean copy of the tracked files on macOS (Apple
clang 21, arm64), `make -j8` took 24–26 s in two trials; a second `make` did
nothing; `make check` passed all tests; `make clean` and `make distclean` worked.

The build remains unverified on Linux: the Docker daemon was not accessible from
the review sandbox.

## Engine performance and the full nine-sample run (December 4, 2026)

Profiling with `sample` located two steps whose cost grew with the square of the
alignment length. Both were replaced with single-pass versions that produce
identical output:

1. The indicator (disjunctive) matrix was assembled by appending one column at a
   time, copying the whole matrix for every column. It is now allocated once.
2. The verbose `RCM:` listing, which the wrapper always requests, rescanned and
   re-parsed earlier columns for every alignment position. Positions with a column
   are now recorded in one pass.

On a synthetic 20,000-column fixture, engine time fell from 36.9 s to 1.1 s. This
is an engine speedup on that fixture, not a whole-pipeline speedup: in the full run
below, preprocessing takes most of the time. The indicator-matrix dump was
byte-identical, and the 206,289-line report was identical apart from k-means hit
counts, which are stochastic. A regression test requires a 40,000-column alignment
to finish within 30 s; the corrected engine needs about 2 s and the previous engine
exceeded the test's 60-second limit. One length and an absolute deadline detect the
former slowdown but do not establish how runtime scales. In separate synthetic runs,
engine time was 2.1 s at 80,000 columns, 5.0 s at 160,000 and 11.4 s at 320,000
(2.4- and 2.3-fold per doubling), with peak memory of about 0.9 GiB at 320,000.

**Full nine-sample example** (`run_S3det_analysis.pl` with the bundled collapse and
annotation files) completed in 199 s on an arm64 Mac:

| Stage | Time |
| --- | --- |
| Merging nine BED files at 200-bp resolution | 133 s |
| Filtering uninformative regions (368,595 retained) | 54 s |
| Writing the region table and alignment | 1 s |
| S3det engine | 9 s |
| Validating and writing the result tables | 1 s |

The largest process used 777 MiB. The whole-genome pattern table
(`samples_collapsed.tab`) occupies 788 MB, the raw S3det output 104 MB, and the
engine's undocumented `disjunctive.txt` dump 22 MB in the engine directory.

Automatic axis selection kept one axis (53.2% of the retained inertia) and found
two groups: the three germinal-center B-cell samples versus the six macrophage and
CD34+ samples, with 26,555 CDRs. The Wilcoxon p-value for adding the second axis
was 0.0157, just above the 0.01 cutoff. Recomputing the test in R from the printed
sample coordinates reproduced all seven engine p-values. Dropping the first sample
in processing order (germinal_center_B_cells_S013AR), as the code did before
correction 7, gives 0.0052 for that test, which would have kept two axes. With two
axes fixed (`-x 2`), the three cell types form three
clusters exactly (second axis 28.9%), with 65,090 CDRs.

These results show that the automatic result is sensitive to the axis-selection
rule at this sample size. They do not justify restoring the skipped-sample
behavior: correction 7 remains, and no method change is made here. Commands,
software versions, input and output hashes, sample order and assignments are recorded
in [the run record](runs/2026-12-04-nine-sample-example.md).

Open items:

- Every run writes `disjunctive.txt` into the engine directory, so concurrent runs
  overwrite each other's copy and read-only installations report an error.
  Concurrent runs should not be considered supported until this is resolved.
- The engine must run from the directory holding `conf.h` and
  `S3det_Wilcoxon_test.R`.
- The build has not been verified on Linux.

## Engine location, per-run debug dump and Linux build (December 4, 2026)

This resolves two open items of the previous section, the shared `disjunctive.txt`
and the working-directory dependency, and tests the build on Debian 12 (arm64 and
emulated x86-64).

- The engine locates its executable (`_NSGetExecutablePath` on macOS,
  `/proc/self/exe` on Linux, otherwise `argv[0]`), resolves symbolic links and
  reads `conf.h` from that directory. A relative `exec_directory`, including the
  default `./`, refers to the same directory. A dynamically allocated path replaces
  the fixed 200-byte buffer for the configuration path. `S3det_interface.pl` no
  longer changes directory before running the engine.
- The indicator-matrix dump is written as `<output>.disjunctive.txt` beside the
  S3det output instead of `disjunctive.txt` in the working directory. If it cannot
  be written, the engine warns and continues; the previous message claimed that the
  run was aborted although it continued.

Tests: the engine runs from an unrelated working directory, directly and through a
symbolic link, using a read-only installed copy that remains unchanged; four
concurrent engine runs sharing a working directory write separate, identical dumps.
Both tests fail with the previous engine. Concurrency is thus established only for
engine runs with distinct output paths; concurrent complete analyses remain
unverified. Test stubs that stand in for the engine now locate their files beside
themselves, as the engine does.

| Platform | Toolchain | `make -j8` | Rerun | `make check` |
| --- | --- | --- | --- | --- |
| macOS 26.6.2, arm64 (working tree) | Apple clang 21.0.0 | built | — | 30 passed |
| Debian 12, arm64 (container, unprivileged user) | GCC 12.2.0 | 17 s | nothing to do | 30 passed |
| Debian 12, x86-64 (emulated container, unprivileged user) | GCC 12.2.0 | 32 s | nothing to do | 30 passed |

The Linux containers used distribution packages: bedtools 2.30.0, R 4.2.2, Python
3.11.2 and Perl 5.36.0, with `TMPDIR` unset, so the `conf.h` default `/tmp/` was used.

Remaining limits: concurrent complete analyses, including preprocessing, remain
unverified; the dump adds about 22 MB per full run beside the outputs; Linux testing
covers only Debian 12 (arm64 and emulated x86-64) with distribution packages.

## Cluster-coordinate printing bounds (branch `fix-cluscoord-bounds`, December 4, 2026)

With `-v`, the engine printed ten values on every `ClusCoord:` line, reading columns
`Ncols-1` down to `Ncols-10` of the cluster-coordinate matrix whatever its number of
axes. With fewer than ten axes this read before the start of the matrix
(AddressSanitizer: heap-buffer-overflow read at `S3det_v2.4.cpp:1196`), so the lines
carried out-of-range values after the valid ones, and the process occasionally died
with SIGBUS (in 1 to 5 of 100 runs of a 12-sample input, measured with the engine of
branch `methods-greenacre-1q`, which shares this loop). The wrapper always runs
the engine with `-v`. The loop now prints min(10, axes) values, as the sample and
residue coordinate loops already did. Coordinates, clustering and the statistical
method are unchanged; the last row (the union of all groups) is still not printed.

Evidence. A new test runs inputs with 1, 4, 8 and more than ten available axes and
requires each `ClusCoord:` line to hold min(10, axes) values, each equal to its
cluster's mean sample coordinate divided by sqrt(lambda) on that axis. It fails on
the predecessor in a plain build (ten values where 1, 4 or 8 are valid) and in a
sanitizer build (heap-buffer-overflow), and passes after the fix in both; 20
consecutive sanitizer runs passed without retries. On the same inputs, the fixed
lines equal the first 1, 4, 8 or 10 fields of the predecessor's lines as printed text,
the 9, 6, 2 or 0 later fields are gone, and every other report line is identical.
The regression suite passes: 31 tests. `make asan` builds a sanitizer engine in
`build/asan/` (engine source instrumented, bundled dependencies not), and `make
check-asan` runs the suite against it with leak detection off.

Additional finding, corrected separately (next section). With this change alone, the
sanitizer still reports a pre-existing out-of-bounds read in residue selection
(`S3det_v2.4.cpp:1411`, line 1407 before this change), which makes `make check-asan`
fail in one test (`test_variance_lines_are_per_axis`). A recover-mode sanitizer run over
the whole suite found it as the one remaining error site in the exercised cases; that
run does not establish that no other error exists. The new test passes `-r 100` so
that a sanitizer build checks the cluster-coordinate bound alone.

Remaining limits: sanitizer runs used Apple clang on macOS only; Linux was not
tested for this change; leak detection was off.

## Residue selection when the selected count is zero (branch `fix-cluscoord-bounds`, December 4, 2026)

For each cluster (and combination of clusters), the engine ranks the residues (positions
with a state) assigned to it by distance, equal distances sharing a rank, selects the
first floor(elements x r/100), where r is the `-r` percentage (default 10), and then
adds every element tied with the last selected one. When that count is 0, as for any
cluster with fewer than ten elements at the default, the tie loop compared
`elements_array[-1]`, read before the array, with the first element (AddressSanitizer:
heap-buffer-overflow read at `S3det_v2.4.cpp:1411`). Whether that cluster selected its
top-ranked tie group or nothing then depended on memory outside the array.

Intended behavior. The published definition (Rausell et al. 2010, supporting
information B.9) takes the best-ranked fraction of each cluster's positions and extends
it to all positions tied with the last one, so ties are only ever extended at a cutoff.
Under the implemented count, a count of 0 has no cutoff, so the selection is empty; the
fix applies exactly that and does not force a residue. The same section rounds the count
up ("rounded to the higher integer"), whereas the implementation rounds down; only
rounding down produces a count of 0 for a non-empty cluster. Changing the rounding can
alter residue selections and CDRs when the fractional count is noninteger; ties may
leave some selections unchanged. It is left to the methods proposal.

Consequence for CDRs. A position is predicted only if every cluster of at least `-m`
sequences (default 3) has a selected residue there. If such a cluster selects nothing,
no CDR is predicted; small inputs at the default `-r 10` therefore report none. In the
nine-sample example every cluster and combination has at least 87,199 elements (count
at least 8,719), in both the automatic and the `-x 2` run, so the zero case does not
arise there. On the predecessor build, the zero cases selected nothing in all 10 runs
tried on macOS: the value read happened not to equal rank 1, so no change in CDRs was
observed, but the outcome was undefined.

Evidence. A new test uses two eight-sample designs whose duplicated columns create exact
ties, and states each cluster's full ranking, the selected residues and the predicted
CDRs with their average ranks, for counts of 0, 1, 2, 3, 4 and 6, with and without ties at
the cutoff (for example, a count of 2 that a tie extends to 3, and a count of 1 that ties
extend to 3). Before the fix, the sanitizer build fails both zero-count cases at line
1411, while the plain build passes them by chance; after the fix both pass. In the six
cases with a count of at least 1, the predecessor gives the same selections and CDRs.
Each targeted regression (this one and the cluster-coordinate test) passed 20
consecutive sanitizer runs without retries. Separately, the full suite passes as built
(`make check`, 32 tests) and against the sanitizer build (`make check-asan`, 32 tests,
one run each, no retries), and a recover-mode sanitizer run over the whole suite reported
no error in the exercised cases; it does not establish that no other error exists.

Remaining limits: only the engine's own source is instrumented; the bundled Newmat,
Cluster and Boost.Regex libraries and the subset routines are not. Leak detection was
off. Sanitizer runs used Apple clang on macOS only, and Linux was not tested.

Not changed here: the loop that records each position's best rank and coverage reads
the full residue ranking (`elements_array[k]`) rather than the selected residues, so the
two could differ if a gap element were ranked before a selected residue. Subsequent
investigation found that this indexing defect is dormant in the current ChromDet engine
because gap elements do not enter its indicator matrix or residue rankings. It was
reproduced in a modified control that includes gap elements. The statistical treatment
of incomplete indicator rows remains unevaluated. This replaces the earlier statement
that gapped protein alignments may trigger the defect, which was too broad.

## Greenacre 1/Q option (branch `methods-greenacre-1q`, December 4, 2026)

The engine computed the 1/Q term of the Greenacre adjustment in integer arithmetic,
so it evaluated to 0 for every alignment with more than one column. The published
S3det method (Rausell et al. 2010, supporting information B.2) uses the real value.
The new option `-G published` uses the real value; `-G legacy`, the default, keeps
the earlier computation bit for bit. The retention rule and the denominator of the
reported shares are unchanged in both modes, as the methods proposal keeps those
decisions separate. Each `.s3` report now states the mode, and the published mode
warns when a retained axis has inertia below 1/Q.

Tests: the default and `-G legacy` give identical coordinates. Published-mode
coordinates match a prediction made only from the legacy run: each axis's inertia
is recovered from its mean squared coordinate, and each axis is rescaled by
(lambda - 1/Q)/lambda. On the 160-column test alignment this rescales coordinates by
0.99 to 0.60 and moves the first axis's share from 89.96% to 90.72%; the observed
values agree with the prediction to print precision. An invalid value is rejected.
The test fails with the previous engine. Thirty-one regression tests passed.

On the full nine-sample example (368,595 regions), published-mode coordinates
matched the same prediction to 8.4 x 10^-6 relative, and the selected axes, the
partition and the set of 26,555 CDRs were identical to the legacy run.

## Greenacre reference mode (branch `methods-greenacre-1q`, December 4, 2026)

`-G reference` implements the retention and inertia-normalization conventions of
`mjca(lambda = "adjusted")` in the R package `ca` (version 0.72, taken from its
source code) while retaining S3det's coordinate scaling. It uses the real 1/Q, keeps
axes with indicator inertia lambda >= 1/Q instead of S3det's lambda >= 1/Q^2, and
divides each adjusted inertia by Greenacre's adjusted total inertia,
(Q/(Q-1)) * (sum of lambda^2 - (J-Q)/Q^2), with the sum over all axes and J the
number of indicator columns. Coordinates are still scaled by the adjusted inertia,
as in the other modes; `mjca` derives its coordinates differently in this mode, so
the reference mode does not reproduce `mjca` as a whole. Legacy remains the default.
The `.s3` report states the mode and the adjusted total inertia, and warns if the
kept adjusted inertias exceed that total.

Independent check: a NumPy reimplementation of `mjca`'s retention, adjusted
inertias and adjusted total, written from its source and working from the Burt
matrix rather than from the engine's indicator matrix, was compared with the engine
on the 160-column test alignment and eight synthetic alignments (4 to 30 samples,
4 to 1,000 columns, 2 to 5 states). This is a comparison with an independent
reimplementation, not a package-level equivalence test; the comparison with the
package itself follows below. Two alignments had more
samples than indicator columns, which takes the engine's other decomposition branch;
in both, reference retention kept fewer axes than S3det's (1 instead of 4, 5
instead of 10). The number of kept axes agreed in every case; the adjusted total
agreed to 2.5 x 10^-10 relative, and shares and coordinates to print precision
(at most 5 x 10^-6 relative). Because the report prints six significant digits,
the proposal's 10^-8 tolerance could be checked only for the adjusted total.
Across 2,999 random alignments the shares of the kept axes never exceeded 100%
beyond round-off (largest excess 1.9 x 10^-14); 541 reached 100% within round-off,
so the engine's warning allows a relative tolerance of 10^-9. This is empirical
evidence, not a proof that the shares cannot exceed 100%, and the warning stays.
The NumPy reimplementation is not part of the test suite.

Direct comparison against the unmodified `ca` 0.72 package has now been performed. All
10 comparable cases agree within engine print precision: retained axes, adjusted
inertias, the adjusted total and shares directly, and coordinates after accounting for
the coordinate-scaling conventions (`mjca` scales sample coordinates by sqrt(lambda),
S3det by sqrt(adjusted inertia); column coordinates follow the same convention in
both). The single-retained-axis case remains unverified against the package because
`mjca` fails on that input. Scripts, fixtures, tolerances, execution failures and
results are preserved in `validation/ca-0.72/`; the integrated-engine comparison is
recorded in `validation/ca-0.72/integrated-c599637/RESULTS.md`.

Regression test: on the 160-column alignment and a 12-sample, 4-column alignment
(lambda = 0.42, 0.26, 0.21 and 0.12, 1/Q = 0.25), each axis's lambda is recovered
from the legacy coordinates, and the sum of lambda^2 is computed directly from the
alignment, without an eigendecomposition. The test checks the reported total, the
kept axes, the coordinates and the shares. Three deliberately broken engines were
each rejected: S3det's retention rule, Benzecri's denominator, and the integer
1/Q. With the integer 1/Q, the kept adjusted inertias exceeded Greenacre's total on
both alignments; with S3det's retention rule, they exceeded it on the 12-sample
alignment. A comment in the S3det source rejects Greenacre's total because shares
"could be greater than 100%"; in these tests that happened only with one of those
two inconsistencies, not in the reference mode. Thirty-two regression tests passed
on macOS.

On the full nine-sample example, reference mode kept all eight axes. The reported
total, 0.2802446, agreed with a recomputation from the run's coordinates to
4.5 x 10^-7 relative. The kept shares sum to 99.9991%, and each differs from the
Benzecri share by less than 0.001 percentage points (PC1 53.2042% against 53.2047%
in published mode). The selected axis, the Wilcoxon p-values, the partition and the
26,555 CDRs were identical to the legacy and published runs.

The change leaves the other modes untouched: legacy- and published-mode sample and
column coordinates and shares were identical to those of commit `6d2497d` on both test
alignments and on the full example.

Remaining limits: the single-retained-axis case is unverified against `ca` 0.72, whose
`mjca` fails on it; agreement beyond print precision is shown only for the adjusted
total; and Linux was not retested for
either `-G` mode, so these results come from macOS (Apple clang, arm64) only.
