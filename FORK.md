# ecorecipes/r-inla

A fork of [hrue/r-inla](https://github.com/hrue/r-inla) that carries fixes
for R-INLA bugs found while writing an independent implementation,
IntegratedNestedLaplaceApproximation.jl, a Julia port of R-INLA.
The bugs have been, or will be, reported upstream by the fork's maintainer;
nothing here is meant to replace upstream R-INLA.

## Branches

* **`devel`** mirrors upstream's `devel`. It has no commits of ours.
* **`fix/NNN-short-slug`**: one branch per upstream report, each a single
  commit on
  [b696fc7](https://github.com/hrue/r-inla/commit/b696fc75833cb35e173a92bd01d8cebaff914687)
  (upstream `devel` when the reports were written, and the commit closest
  to the 26.11.21 release), ready to become an upstream pull request. `NNN`
  is the number of the report. The commit message says what was wrong and
  what the fix does.
* **`fixes`**: b696fc7 plus
  * the fixes that the Julia implementation applies (cherry-picked from the
    topic branches, one commit each), and the documentation and licensing
    fixes, which do not change results;
  * backports of the upstream commits after b696fc7 that fix the same bugs
    (their messages name the upstream commit), and fixes of bugs that
    upstream removed the code of or fixed only in part (hrue/r-inla#130);
  * this file.

  Topic branches whose fix is not on `fixes`: the behaviour is kept by the
  Julia implementation's R-INLA-compatible mode, so `fixes` keeps it too
  (`fix/044`, `fix/045`, `fix/046`, `fix/076`, `fix/077`, `fix/079`,
  `fix/094`), the fix changes results that are not bugs (`fix/081`, a
  replacement of the Gauss–Hermite rule for licensing reasons), or it
  enables an option with known problems (`fix/083`). Two are on `fixes` in
  part: `fix/057` (the loglogisticsurv label only) and `fix/030`
  (`inla.pc.ddof()` only; the program's pc.dof table, which the
  R-INLA-compatible mode reproduces, is unchanged). `fix/095`
  (`inla.cpo()`) is on `fixes` although the Julia implementation repairs
  `inla.cpo()` differently: it refits without the observation instead of
  using classic mode's manual CPO, so the two agree only up to their
  approximations. Likewise `fix/098` (the log densities of skew-corrected
  draws) and `fix/099` (`inla.1djmarginal()`): the Julia implementation
  evaluates the skew-normal exactly where R-INLA uses its spline tables and
  `sn::qsn()`'s solvers.

Bugs already fixed upstream have no topic branch.

## Building

`fixes` builds as R-INLA 26.11.21 does; the program built from it serves
as the reference for the models that the fixed bugs affect
(`Version_26.11.21-fixes`). Install the R package from `rinla/` (`package/`
is upstream's symlink-free copy, which is not updated here).
