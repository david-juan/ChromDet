# Execution log: S3det `-G reference` against `ca` 0.72

Every run of the comparison, in order, including failed runs, failed criteria and engine crashes.
December 4, 2026; macOS 26.6.2 (arm64). Console excerpts are verbatim except that `<dir>` replaces the temporary
directory of the comparison. Runs 1-4 used the scratch copy of `scripts/compare_with_ca.R` as it stood at
the time; runs 5-6 used the version in this directory.

## Run 1: script error, no results

The first version of the script stopped at its final `rbind` ("numbers of columns of arguments do not
match"): one case raised an error, and the error handler returned a row with fewer columns. The error
message of the case was lost. Script defect; no comparison result.

## Run 2: initial tolerances; one engine crash, one `ca` failure, one failed criterion

Console output up to the summary line (the provenance lines that followed are omitted):

```
sh: line 1: 90098 Bus error: 10           '<dir>/engine/S3det_v2.4.exe' -i <dir>/work/inputs/02_small_N12_Q4.fa -o <dir>/work/runs/02_small_N12_Q4.s3 -v -x 2 -s 0 -G reference > '<dir>/work/runs/02_small_N12_Q4.stdout' 2> '<dir>/work/runs/02_small_N12_Q4.stderr'
Cases that could not be compared:
             02_small_N12_Q4.fa       09_synthetic_N30_Q4_S2.fa 
"engine exited with status 138"     "argumentos no compatibles" 
                     case  N    Q    J inputs_identical axes_ca axes_engine
       01_fixture_N9_Q160  9  160  320             TRUE       8           8
           03_ties_N9_Q15  9   15   30             TRUE       4           4
   04_synthetic_N4_Q12_S2  4   12   24             TRUE       3           3
   05_synthetic_N6_Q40_S3  6   40  104             TRUE       5           5
  06_synthetic_N9_Q300_S4  9  300 1009             TRUE       8           8
   07_synthetic_N9_Q25_S2  9   25   50             TRUE       8           8
  08_synthetic_N11_Q80_S5 11   80  339             TRUE      10          10
   10_synthetic_N25_Q6_S3 25    6   18             TRUE       5           5
 11_synthetic_N8_Q1000_S2  8 1000 2000             TRUE       7           7
 tied_axes total_ratio share_ratio adj_ratio adj_rows_ratio rows_ratio
         0      0.9387       0.948     0.945          0.280      0.972
         4      0.8404       0.139     0.139          0.681      4.669
         0      0.0462       0.807     0.807          0.109      0.961
         0      0.3575       0.914     0.914          0.339      0.987
         0      0.9385       0.999     0.999          0.625      0.988
         0      0.2668       0.937     0.937          0.599      0.998
         0      0.4838       0.812     0.812          0.648      0.990
         0      0.8586       0.917     0.917          0.225      0.992
         0      0.1533       0.858     0.858          0.513      0.995
 cols_ratio rows_sin_ratio cols_sin_ratio  pass
      0.998          0.714          0.646  TRUE
      7.696          0.155          0.408 FALSE
      0.978          0.769          0.665  TRUE
      0.995          0.711          0.656  TRUE
      1.000          0.707          0.601  TRUE
      0.998          0.647          0.657  TRUE
      1.000          0.667          0.629  TRUE
      0.992          0.517          0.686  TRUE
      0.995          0.695          0.644  TRUE

All cases pass: FALSE 
```

- **Case 02, engine execution failure:** exit status 138, SIGBUS ("Bus error: 10"). No retry existed yet.
- **Case 09, not compared:** `mjca` itself stops ("argumentos no compatibles" is R's "non-conformable
  arguments" in the Spanish locale); see `diagnostics_console.txt`.
- **Case 03, failed initial criterion:** for tied axes the coordinates were compared elementwise after an
  orthogonal Procrustes rotation; ratios 4.669 (rows) and 7.696 (columns) exceeded the bound of 1. The
  criterion was then shown to be invalid for tied axes (`scripts/diagnose_tied_criterion.R`): applied to exact
  rotations of `mjca`'s own coordinates rounded to six digits, it failed in 67% (columns) and 46% (rows) of
  200 trials. It was replaced by the Gram-matrix test for tied blocks only, which failed none of those trials
  and detected every 1e-4 discrepancy. The bound was not changed; the replaced criterion's values are still
  reported in `results.tsv` (`rows_procrustes_tied_info`, `cols_procrustes_tied_info`).

## Investigation of the case 02 crash (engine `5f6a26f` unless stated; option `-v -s 0`)

| Runs | Options | Non-zero exit statuses |
|---|---|---|
| 20 | `-x 2 -G reference` | 0 |
| 20 | `-x 2 -G legacy` | 0 |
| 20 | `-x 2 -G published` | 0 |
| 20 | `-x 1 -G reference` | 1 |
| 100 | `-x 1 -G legacy` | 1 |
| 100 | `-x 1 -G reference` | 5 |
| 100 | `-x 1 -G legacy`, engine `6d2497d` | 0 |

Crashed and completed runs reported the same partition (`CL:` lines identical), so the crash does not follow
from the clustering result. These rates do not distinguish the engines or modes.

AddressSanitizer builds (`c++ -std=c++11 -O1 -g -fsanitize=address -fno-omit-frame-pointer`, S3det source of the
given commit, linked against the bundled dependency objects), case 02 with `-v -x 1 -s 0`:

| Engine | Inputs and options | Result |
|---|---|---|
| `fe07c9d` | case 02 | exit 134; `heap-buffer-overflow`, `READ of size 8`, `main S3det_v2.4.cpp:1196` |
| `5f6a26f` | case 02, `-G legacy` and `-G reference`; cases 01 and 03, `-G legacy` | exit 134; `heap-buffer-overflow`, `READ of size 8`, `main S3det_v2.4.cpp:1253` |

Both lines are in the loop that prints `ClusCoord:` lines under `-v`, which reads ten columns back from the
last whatever the number of axes. (One `5f6a26f` invocation received `-G legacy` as a single argument and
was rejected by option parsing; it is not counted.)

## Run 3: final criteria, with retry

Gram-matrix test for tied axes and up to three attempts for engine runs killed by a signal. Engine exit
statuses: `0` for all ten compared cases (no retry needed). All ten compared cases within bounds; case 09
not compared.

## Run 4: no slack (`NO_SLACK=1`)

Inertia comparisons all within the printing bounds. Coordinate comparisons exceed the pure printing bound
on case 02 (rows 5.49e6, columns 1.68e7) and case 03 (columns 1.15e8), only at entries that are zero in exact
arithmetic (`diagnostics_console.txt`). Engine exit statuses all `0`.

## Runs 5-6: recorded results (this directory)

Same script logic as runs 3-4, rerun from the fixtures in `inputs/` with English messages (`LANGUAGE=en`):
`results.tsv` / `results_console.txt` and `results_noslack.tsv` / `results_noslack_console.txt`. Engine exit
statuses: `0` for all ten compared cases in both runs; `execution_failures` = 0. The case 09 engine run is not
attempted because `mjca` fails first. The numbers of run 5 equal those of run 3.
