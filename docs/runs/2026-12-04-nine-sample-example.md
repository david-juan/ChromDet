# Full nine-sample example: run record (December 4, 2026)

The complete example in `test/` ran end to end in 199 s and exited 0. Automatic
axis selection gave two groups; with two axes fixed, the three cell types separated.
This record allows the run to be repeated and its outputs compared. The run's files
are not committed to the repository. When this record was written, they remained in
the analysis session's temporary scratchpad, which may be cleared; all of them can be
regenerated from the inputs with the commands below.

## Code and platform

| Item | Value |
| --- | --- |
| Code | Engine sources and scripts identical to commit `4efacc5` on `correctness-and-failsafe` |
| Engine build | `g++ -std=c++11 -O1` with the bundled dependencies (the command in the validation notes), not `make` |
| Engine binary SHA-256 | `b7a4e73e094ec6fb4a8ce4da4f90c6a2357985512522c2fb6dc5c01b7a26a4b9` |
| Platform | macOS 26.6.2 (25G83), arm64 |
| Compiler | Apple clang 21.0.0 (clang-2100.3.34.2) |
| Tools | Perl 5.34.1, bedtools 2.31.0, R 4.2.1, Python 3.11.8 |

Git blob IDs of the sources used: `S3det_v2.4.cpp` a392dfc3, `S3det_v2.4.h` 38a9d746,
`S3det_Wilcoxon_test.R` 8920bb24, `conf.h` bd3e648e, `run_S3det_analysis.pl` 93a935b4,
`prepare_S3det_analysis.pl` 093ebd7c, `S3det_interface.pl` 59a9dc35.

## Commands

`DATA` is a copy of `test/`, and `ENGINE` a directory holding the built engine,
`conf.h` and `S3det_Wilcoxon_test.R`.

```sh
perl scripts/run_S3det_analysis.pl -d "$DATA" -c "$DATA/States_collapse.txt" \
  -a "$DATA/Samples_beds.tsv" -s "$ENGINE" -v
```

Sensitivity check, in a fresh directory `FIXED` holding copies of
`samples_collapsed_filtered.fa` and `samples_collapsed_filtered.tab` from `DATA`:

```sh
perl scripts/S3det_interface.pl -d "$FIXED" -s "$ENGINE" -c "-x 2"
```

Independent recomputation of the axis-selection p-values from the `SeqCoord:` lines
of the automatic run, `grep '^SeqCoord' samples_collapsed_filtered.s3 | cut -f2- > coords.tsv`:

```r
x <- read.table("coords.tsv", sep = "\t", row.names = 1)
cum <- t(apply(as.matrix(x)^2, 1, cumsum))   # cumulative squared distance up to each axis
p <- function(m) sapply(1:(ncol(m) - 1), function(i)
  wilcox.test(m[, i], m[, i + 1], alternative = "less", exact = nrow(m) <= 50)$p.value)
p(cum); p(cum[-1, ])                          # all samples; first sample dropped
```

## Inputs (SHA-256)

| File | SHA-256 |
| --- | --- |
| `BI_Mobilized_CD34_Primary_Cells_1480_11_All_cell_types_segments.bed` | `04b53faa2fbe3acd0ff829a79b536914847b46478fd6ab5818c5ce8f6dd50ebd` |
| `BI_Mobilized_CD34_Primary_Cells_1536_11_All_cell_types_segments.bed` | `75896007fc0df941cc518a3f319ebb2a537840aa692a071e450de77c9d9b94a5` |
| `BI_Mobilized_CD34_Primary_Cells_1549_11_All_cell_types_segments.bed` | `b21b931b53258007afc1beefda80c66c7f92f51c9a7e6fd866c90d660fad504d` |
| `S001MJH1_M1_11_All_cell_types_segments.bed` | `038f20c4e2401ee1e5a911078b9d068d0245a69f2c22002529e0d72188da4ffb` |
| `S001S7H2_M1_11_All_cell_types_segments.bed` | `7c4ae7365879674fc55123cdab4c0cae41fd80430bfdcb802aeb1952d245f982` |
| `S0022IH2_M1_11_All_cell_types_segments.bed` | `c38eb25116e740e52908419fc9e94be3c3817fca218aaf7c96bc29d249608b8f` |
| `S00W0DH1_11_segments.bed` | `15ca913fc5da2abd1b6338572ae1da3f6a8a6e182c282b935cae6f6f08b5298b` |
| `S00Y9OH1_11_segments.bed` | `bb4982601fdd90f3d32c9f1f93273f9e2c376b93ef125be42ca4b8e50dfeb617` |
| `S013ARH1_11_segments.bed` | `f99836276cdd1d1f77c44bcaf0d628138f99d385e78236c00dc63c7ea026cab0` |
| `Samples_beds.tsv` | `f39d6732a1dddab0722003a0ee038d3df17522561ebab3e6846f357972ebea7c` |
| `States_collapse.txt` | `9f4205d0df923e4d60b06d5a74eed24b3b5ddd5abcaead1d2214a518b70511bd` |

## Sample order

`prepare_S3det_analysis.pl` processes the BED files in the order in which the
filesystem lists the data directory (a copy of `test/` on APFS here). That order
sets the sample order of the region table, the alignment and the engine's
coordinate output, and so determined which sample the code dropped before
correction 7. The result tables below are grouped by cluster and do not preserve it.

| Order | BED file | Sample |
| --- | --- | --- |
| 1 | `S013ARH1_11_segments.bed` | germinal_center_B_cells_S013AR |
| 2 | `S001MJH1_M1_11_All_cell_types_segments.bed` | macrophage_venous_blood_S001MJ |
| 3 | `S00W0DH1_11_segments.bed` | germinal_center_B_cells_S00W0D |
| 4 | `S00Y9OH1_11_segments.bed` | germinal_center_B_cells_S00Y9O |
| 5 | `BI_Mobilized_CD34_Primary_Cells_1480_11_All_cell_types_segments.bed` | mobilized_CD34_R01480 |
| 6 | `BI_Mobilized_CD34_Primary_Cells_1536_11_All_cell_types_segments.bed` | mobilized_CD34_R01536 |
| 7 | `S001S7H2_M1_11_All_cell_types_segments.bed` | macrophage_venous_blood_S001S7 |
| 8 | `S0022IH2_M1_11_All_cell_types_segments.bed` | macrophage_venous_blood_S0022I |
| 9 | `BI_Mobilized_CD34_Primary_Cells_1549_11_All_cell_types_segments.bed` | mobilized_CD34_R01549 |

## Timings

| Stage | Time |
| --- | --- |
| Merging nine BED files at 200-bp resolution | 133 s |
| Filtering uninformative regions | 54 s |
| Writing the region table and alignment | 1 s |
| S3det engine | 9 s |
| Validating and writing the result tables | 1 s |
| Total | 199 s |

The largest process used 777 MiB (maximum resident set size). The `-x 2` rerun was
not timed.

## Validation checks

- All checks of `S3det_interface.pl` passed: completion markers (`SC`, `GD`, `PR`
  all `YES`), finite variances and coordinates, group count and labels, per-axis
  variances summing to the reported total, alignment length equal to the number of
  indexed regions, and a valid position and one state per sample for every CDR.
- 9 of 9 samples analyzed; no sample removed as an outlier; 368,595 alignment
  columns and 368,595 indexed regions; no column removed as gappy.
- The R recomputation reproduced all seven engine p-values.
- Result tables: chromatin space 1 header line + 9 samples; CDR table 1 header
  line + 26,555 rows (automatic) or 65,090 rows (`-x 2`), matching the `RE:` lines.

## Axis selection

Wilcoxon p-values for adding axes 2 to 8 (cutoff 0.01): 0.0157, 0.17, 0.068, 0.218,
0.218, 0.365, 0.273. With the first sample in processing order,
germinal_center_B_cells_S013AR, dropped (the behavior before correction 7): 0.00521,
0.139, 0.0415, 0.191, 0.191, 0.36, 0.253. Which sample the old code dropped depended
on directory order, so this comparison applies to this order only. The automatic run kept one
axis. The skipped-sample behavior is not restored; the fixed-axis run documents
sensitivity to the selection rule.

## Sample assignments

| Sample | Automatic: PC1 (53.2%) | Automatic cluster | `-x 2`: PC2 (28.9%) | `-x 2` cluster |
| --- | --- | --- | --- | --- |
| germinal_center_B_cells_S013AR | -0.618752 | 1 | -0.0682946 | 1 |
| germinal_center_B_cells_S00W0D | -0.407865 | 1 | -0.0601273 | 1 |
| germinal_center_B_cells_S00Y9O | -0.574293 | 1 | -0.051159 | 1 |
| macrophage_venous_blood_S001MJ | 0.338452 | 2 | -0.315641 | 2 |
| macrophage_venous_blood_S001S7 | 0.329315 | 2 | -0.320372 | 2 |
| macrophage_venous_blood_S0022I | 0.343434 | 2 | -0.307641 | 2 |
| mobilized_CD34_R01480 | 0.220775 | 2 | 0.397678 | 3 |
| mobilized_CD34_R01536 | 0.23533 | 2 | 0.364616 | 3 |
| mobilized_CD34_R01549 | 0.133603 | 2 | 0.360941 | 3 |

PC1 coordinates are identical in both runs. Automatic run: 26,555 CDRs; `-x 2`:
65,090 CDRs.

## Outputs (SHA-256, line counts)

| File | Lines | SHA-256 |
| --- | --- | --- |
| `samples_collapsed.tab` (regenerable, 788 MB) | 15,478,458 | `f7a887bbf505cc415ee34ae347b76b7eb13c91f5701a2fdbc286a1826c5720cd` |
| `samples_collapsed_filtered.tab` | 368,596 | `bf387f83e466ad6b27759f74d3c972de8277862c7cdfc72087867d4d8ccab0f9` |
| `samples_collapsed_filtered.fa` | 18 | `68cb07b7a0e8ec57660cba6f433c8d5b8ff30943fbf22b7e217839f612b86915` |
| `samples_collapsed_filtered.s3` (automatic) | 1,781,968 | `86eef0713c6d476f3d9a4b0aa70e2fa90c674e4314cfc58407989d74551a84b6` |
| `samples_collapsed_filtered_chromatin_space.tsv` (automatic) | 10 | `e142458545a3fd322e726fd2aeecbf3befc6164efd9073e6873bad0becaedae8` |
| `samples_collapsed_filtered_CDRs.tsv` (automatic) | 26,556 | `265f142f38b00fce761ab78ae8a06abbbb5dd176ae59ff43772c9045adb1271c` |
| `samples_collapsed_filtered.s3` (`-x 2`) | 2,140,058 | `f038f5e4e847cbbd7b7dca568d6f468a0d86ce704d401fb271eedbf2f679ed8e` |
| `samples_collapsed_filtered_chromatin_space.tsv` (`-x 2`) | 10 | `ec3d506576c358b45d397d1f2900562f2db80c02e43ab6f21f2690c31665598f` |
| `samples_collapsed_filtered_CDRs.tsv` (`-x 2`) | 65,091 | `3dfbd392619c1da339eb2294118913324bf65ba67325df48a9d649935b651aad` |

The preprocessing outputs depend only on the inputs and on the order in which the
filesystem lists the BED files, which sets the sample order (issue L1); on another
filesystem their hashes can differ. The `.s3` files
contain k-means hit counts, which vary between runs, so their hashes are not
expected to repeat. The result tables repeat only if clustering returns the same
partition with the same cluster numbering.
