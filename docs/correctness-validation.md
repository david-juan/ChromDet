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
