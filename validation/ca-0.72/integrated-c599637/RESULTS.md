# Pinned-`ca` comparison repeated on the integrated engine

December 4, 2026. Branch `methods-greenacre-integrated` (local, unpushed): merge commit `97eadb7` (the merged
correctness baseline) plus `cb8ec98` (cherry-pick of `6d2497d`, `-G published`) and `c599637` (cherry-pick of
`5f6a26f`, `-G reference`). Legacy remains the default. The later documentation-only commit `4b348d6` does not
change the engine. Engine SHA-256 `c724e7cfc2b6fe2fe44c371ba2544768fa7fd3812e44e8553ff5eefb9d077101`
(Apple clang 21, arm64). Same `ca` 0.72 private library, R 4.2.1, scripts, fixtures (hashes verified against
`../inputs.sha256`) and tolerances as `../README.md`; commands as there, with `LANGUAGE=en`, the engine above and
outputs written here.

## Outcome

- **Numerical agreement:** within print precision in all 10 comparable cases, for retained axes, adjusted
  inertias, adjusted total, shares and coordinates. Every ratio and convention check in `results.tsv` and
  `results_noslack.tsv` is identical to the run recorded in `../results.tsv` and `../results_noslack.tsv` on
  `5f6a26f`. The no-slack run again exceeds the pure printing bound only at the coordinate entries that are zero in
  exact arithmetic, as recorded there.
- **Execution failures:** none. Every engine exit status is `0`, in both runs, with no retry.
- **Not compared:** case 09 (one retained axis), because `ca` 0.72 `mjca` itself fails on it ("non-conformable
  arguments"); it remains unverified against the unmodified package.

## Integration checks

- Both cherry-picks have the same patch IDs as the original commits (`6d2497d`: engine `903a3a65`, README and
  engine readme `849b90da`; `5f6a26f`: `d6cb28ec`). The only conflicts, in `docs/correctness-validation.md` and
  `tests/test_regressions.py`, were additive: both sides were kept, the baseline's first.
- `make check` and `make check-asan` each passed 34 tests, one run each without retries (macOS only; sanitizer
  instruments the engine source only, leak detection off).
