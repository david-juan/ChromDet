# ChromDet
A method to classify different cell types from their epigenomic profiles and detect genomic regions determining this classification.
This repository contains a modified version of S3det (Rausell et al. PNAS 2010) adapted to perform epigenomic analyses of sample segregation into different cell types. These modifications include an update to the boost library v1.64 (http://www.boost.org/), a more informative verbose output, and minor bug fixing. It also contains several scripts aimed to facilitate this analysis by providing an interface with S3det and retrieving easy to use output files containing the obtained Chromatin Sample Space and the Chromatin Determining Regions (CDRs).

## Installation

The current version has been tested on macOS and on Debian 12 Linux (arm64 and
emulated x86-64); see step 3 below.

### Directories

-  S3det distribution slightly modified (from the v2.2 by Antonio Rausell) to allow a higher number of variables and provide a more informative output (https://github.com/david-juan/ChromDet/tree/master/S3Det_modified/)
-  Scripts for input pre-processing, S3det execution and output formating (https://github.com/david-juan/ChromDet/tree/master/scripts/)
-  Test files for performing an example toy analysis involving 9 samples from the original article (Carrillo-de Santa Pau et al.) (https://github.com/david-juan/ChromDet/tree/master/test/)

### Steps

#### 1) Download ChromDet (https://github.com/david-juan/ChromDet/archive/master.zip)

#### 2) Uncompress ChromDet
-  ./unzip ChromDet-master.zip

#### 3) Install S3det
-  cd ChromDet/S3Det_modified/
-  make (or make -j8 to compile in parallel)
-  make check (optional: runs the regression tests; needs Python 3, Perl, bedtools and R)
-  make check-asan (optional: runs the same tests against an AddressSanitizer build of the engine;
   needs a compiler that supports `-fsanitize=address`)

The build needs only a C/C++ compiler, make, tar and bzip2. It compiles the bundled
Newmat, Cluster and Boost.Regex sources directly, takes about half a minute with
`make -j8`, and can be rerun. `make clean` removes build products; `make distclean`
also removes the dependency sources extracted from the bundled archives. The build
and test suite pass on macOS (Apple clang 21, arm64) and have been tested on Debian
12 (GCC 12.2) on arm64 and on emulated x86-64; other Linux systems are untested.

S3det writes temporary files to `$TMPDIR`, or to `tmp_directory` in
`S3Det_modified/conf.h` when `TMPDIR` is unset. It calls R as `R` from `PATH` unless
`order` in `conf.h` gives another command. S3det finds `conf.h` and
`S3det_Wilcoxon_test.R` in the directory of its executable, following symbolic
links, so it can run from any working directory and from a read-only installation;
the three files must stay together.

## Running S3det

### Files

-  Master Script for Sdet analyses (https://github.com/david-juan/ChromDet/tree/master/scripts/run_S3det_analysis.pl)
-  Pre-processing script (https://github.com/david-juan/ChromDet/tree/master/scripts/prepare_S3det_analysis.pl)
-  Script for running S3det and formating its output (https://github.com/david-juan/ChromDet/tree/master/scripts/S3det_interface.pl)
-  Bedfiles containing chromating states segmentations for the samples to analyse (nine examples at https://github.com/david-juan/ChromDet/tree/master/test/).
-  Chromatin states collapses definition (an example at https://github.com/david-juan/ChromDet/tree/master/test/States_collapse.txt)
-  Samples human readable names (an example at https://github.com/david-juan/ChromDet/tree/master/test/Samples_beds.tsv)

#### Output Files

##### Main output files

- Chromatin space file. A tsv file containing the coordinates of the samples in the Chromatin Space, as well as to what cluster tehy belong
- Chromatin Determinants Regions (CDRs) File. A tsv file containing the genomic coordinates of the CDRs, as well as to the split of which clusters they contribute and their pattern of collapsed chromatin states in the different samples.

##### Other output files

- Whole genome patterns of original chromatin states. A tsv file containing the genomic coordinates of every region of the genome characterized by a different pattern of collapsed chromatin states along different samples than their neighbouring regions.
- Filtered regions with patterns of collapsed chromatin states. A tsv containing the genomic coordinates of every region of the genome with a pattern of collapsed chromatin states along different samples considered informative.
- Fasta file of the filtered regions with patterns of collapsed chromatin states. A fasta file, where regions with patterns of collapsed chromatin states along different samples are represented as gap-free aligned sequences of chromatin states for every sample.
- S3det raw resuls. File with the raw output for S3det
- Indicator-matrix dump. A debug file (`<raw output>.disjunctive.txt`) beside the raw S3det output; ChromDet does not read it


### External software requirements

-  Pre-processing script requires bedtools 2 or higher to be installed (http://bedtools.readthedocs.io/en/latest/)

### Steps

#### 1) Go to scripts dir

-  cd ChromDet/scripts

#### 2) Run the complete analysis (minimal)

-  ./run_S3det_analysis.pl -d \<dir containing the bedfiles\>

### 3) Run the complete analysis (recommended)

-  ./run_S3det_analysis.pl -d \<dir containing the bedfiles\> -c \<file with the equivalences between chromatin states and their collapse\> -a \<file with human meaningful names for the samples\> -s \<path to the directory containining S3det\> -v

#### Toy Example

-  ./run_S3det_analysis.pl -d ../test/ -c ../test/States_collapse.txt -a ../test/Samples_beds.tsv -s ../S3Det_modified/ -v

## How to cite

Automatic identification of informative regions with epigenomic changes associated to hematopoiesis 
Enrique Carrillo de Santa Pau, David Juan, Vera Pancaldi, Felipe Were, Jose Ignacio Martin-Subero, Daniel Rico, Alfonso Valencia bioRxiv 082917; doi: https://doi.org/10.1101/082917

## Correctness checks

Run the focused regression suite from the repository root:

```sh
python3 -m unittest discover -s tests -v
```

To include the complete synthetic nine-sample pipeline test, point to a directory
containing the built engine, its `conf.h`, and `S3det_Wilcoxon_test.R`:

```sh
CHROMDET_ENGINE="$PWD/S3Det_modified" python3 -m unittest discover -s tests -v
```

The tests require Perl, bedtools, R/Rscript, and a C++ compiler. Tests needing an
unavailable external tool are explicitly skipped. Fixtures and compiled test
programs are created in temporary directories; the example data are not changed.

The corrected preprocessing preserves BED half-open endpoints, keeps the last
informative region, merges only adjacent intervals, and honors `-h F`. Failed
external commands now stop the analysis with a nonzero exit status. The Wilcoxon
step retains all samples and isolates its temporary files between concurrent runs.
Each engine run writes its debug dump of the indicator matrix beside its own output,
so concurrent engine runs with distinct output paths do not write to a shared file.
Concurrent complete analyses remain unverified.
R is resolved from `PATH` by default; `S3Det_modified/conf.h` can specify an absolute
R executable path.

CDR tables now contain `#Chr`, `Start`, `End`, `ClustersSplit`, followed by one
column per sample containing its collapsed chromatin state. This corrects the
previous header/data mismatch; downstream readers of the old malformed layout
must be updated.

`S3det_interface.pl` checks the S3det report before writing results. It writes the
chromatin-space and CDR tables to temporary files and renames them into place only
when both are complete. A run stops with a nonzero exit status, and publishes no
new chromatin-space or CDR table, when S3det fails or finishes incompletely,
removes samples as outliers, cannot choose the number of axes automatically, or
reports invalid values or CDR rows. Messages name the samples or axes involved.

Tables left by an earlier run under the same names are then renamed with a
`.stale` suffix (`.stale.2`, and so on), never deleted, so they cannot be mistaken
for results of the failed run. `run_S3det_analysis.pl` does the same when
preprocessing fails. The raw S3det output (`.s3`) and the preprocessing files are
still written directly and can come from a failed run.

Chromatin-space headers give each axis's own share of the retained inertia, for
example `PC2 (8.6%)`. Tables produced before this correction show running totals
over axes 1 to *k* instead.

A fixed number of axes can be supplied with `-f "-x N"` (`run_S3det_analysis.pl`)
or `-c "-x N"` (`S3det_interface.pl`); choosing it is an analytical decision.

The engine option `-G published` evaluates the 1/Q term of the Greenacre adjustment
as a real number, as in the published S3det method; the default, `-G legacy`, keeps
the earlier computation, in which 1/Q evaluates to 0. Pass it with `-f "-G published"`
or `-c "-G published"`. For genome-wide region sets the difference is negligible; for
small sets of regions it changes coordinates and reported shares substantially.
`-G reference` implements the retention and inertia-normalization conventions of
`mjca(lambda = "adjusted")` in the R package `ca` while retaining S3det's coordinate
scaling: it keeps only axes with inertia of at least 1/Q and reports each axis's
share of Greenacre's adjusted total inertia, so the shares need not sum to 100%.
Compared directly with the unmodified `ca` 0.72 package, it agrees within engine print
precision in all 10 comparable cases: inertias directly, and coordinates after
accounting for the coordinate-scaling conventions. The single-retained-axis case remains
unverified because `mjca` fails on it (see `validation/ca-0.72/`). Legacy remains the
default; whether another mode should replace it is an open methodological decision.

See [validation notes](docs/correctness-validation.md) for the checked cases,
build procedure, and remaining limitations.
