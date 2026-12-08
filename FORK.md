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
  what the fix does. `fix/124`, `fix/127` and `fix/131` are the
  exceptions: single commits on `fix/122`, `fix/126` and `fix/125`, whose
  code they need (each pair belongs in one pull request).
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
  (`fix/044`, `fix/045`, `fix/046`, `fix/068`, `fix/076`, `fix/077`,
  `fix/079`, `fix/094`, `fix/110`, `fix/112`, `fix/113`), the Julia
  implementation has no counterpart (`fix/115`, the configurations'
  matrices), the fix changes results that are not bugs (`fix/081`, a
  replacement of the Gauss–Hermite rule for licensing reasons), it enables
  an option with known problems (`fix/083`), it changes only an example
  of the documentation (`fix/109`), or only the lines that R keeps of the
  program's logs (`fix/133`, `inla.collect.logfile()`).
  `fix/068` was on `fixes` until the
  Julia implementation's `inla_rerun` took the official stencil (a revert
  commit). Two are on `fixes` in part: `fix/057` (the loglogisticsurv
  label only) and `fix/030` (`inla.pc.ddof()` only; the program's pc.dof
  table, which the R-INLA-compatible mode reproduces, is unchanged).
  `fix/095` (`inla.cpo()`) implements `cpo.manual` in compact mode as the
  Julia implementation computes it (a fit without the observation, and its
  CPO and PIT by adaptive quadrature against the fit's Gaussian predictor);
  classic mode's manual CPO is left as it is. `fix/118` (the
  interpolated marginals of the hyperparameters) scales `numint.abserr` at
  each point with the integral's fall-off, `exp(-t^2/2)`, and drops the
  points whose estimate is not positive, as the Julia implementation does;
  another rule that makes the integrals converge would give marginals that
  agree to the integrals' accuracy, not bit for bit. `fix/119`
  (`control.inla`'s `diagonal`) keeps the diagonal in the trust region's
  damped precision, `(Q + d)(1 + lambda) + lambda`, and in `config$Q`, as
  the Julia implementation does; with the default `diagonal = 0` the
  program computes as before, bit for bit. `fix/120` takes the robust
  quadratic fit's Newton step only where the fit is convex, and otherwise
  the best point seen, so the optimiser's path changes where a line search
  took a concave fit's maximum (bfgs3's fallback where its sectioning
  stalls, and bfgs4's parallel sectioning with `parallel.linesearch`), and
  `fix/121` keeps the parallel sectioning's steps with their values when
  it drops non-finite ones. `fix/122` takes the steps of the VB correction
  of the mean in units of the nodes' sds (their covariance columns scaled
  by 1/sd), so that the `FLT_EPSILON` added to its matrix, and the
  threshold of its pseudo-inverse, are relative to each node's variance
  and the correction does not depend on the units of the covariates, as
  the Julia implementation does; elsewhere the corrections take other
  steps and stop at other points, which moves posterior means by up to
  1e-3 sd in the Julia implementation's tests (3e-8 sd typically).
  `fix/123` evaluates the log posterior at the mode before each of the two
  evaluations of the skewness correction, so that each starts from the
  mode's latent field, as the Julia implementation does; elsewhere that
  changes where later inner optimisations start, and so their last bits.
  `fix/124` adds `c W W^T` to the VB correction's matrix, `W` an orthonormal
  basis (modified Gram-Schmidt) of the constraint rows that lie on the
  corrected nodes, in the units of the steps, and `c` the matrix's largest
  diagonal element: with `fix/122` alone the matrix was only `FLT_EPSILON`
  along the combinations that the constraints fix, and the steps followed
  the rounding in the gradient there (0.3 sd in a restricted spatial
  regression), as the Julia implementation does. Combinations of rows that
  each also reach other nodes are not found. Elsewhere (a sum to zero over
  a small term) only the last bits change: posterior means move by 1e-12
  sd typically and by at most 7e-4 sd in the Julia implementation's tests.
  `fix/125` (no bound on the likelihood's curvature: `cmin = -Inf`, which
  R-INLA on Linux, and `fixes` everywhere since `fix/054`, reads so):
  where the precision of a Newton iteration is not positive definite, the
  tabulation returns an error instead of asserting (`Q->a[0] >= 0`), and
  the iteration takes the step of the curvature bounded at 0, halved until
  the log density of the latent field rises; and where the trust region
  ends above its smallest `lambda`, the iterations continue without the
  damping from its mode, as the Julia implementation does. Where they fail
  there too, the damped approximation is kept, as before, with a warning
  (the official program's result, bit for bit). Fits with a bound on the
  curvature change only where the trust region ended early and the
  undamped iterations then converge: in the Julia implementation's goldens
  the trust region ends early 18 times, 17 of them keep the damped
  approximation (a Student-t regression with `cmin = Inf` among them, as
  with `cmin = 0` in the report's reproducer), the undamped iterations
  converge once (one point of a Gaussian fit with a minus-log-gamma
  mixture, whose integration grid gains a point), and that golden alone
  changes.
  `fix/126` computes the censored and truncated terms of the survival
  likelihoods from each family's log survival function instead of from
  differences of its CDF clamped to `[eps, 1 - eps]` (a closed form for the
  exponential, Weibull, Gompertz and log-logistic families, Rmath's log
  upper tail for the gamma families and fmri, the approximation's own
  `log S` for lognormalsurv), keeping the floor of an observed interval's
  probability at `eps` and bounding `log S` below at `-DBL_MAX`, as the
  Julia implementation does. Where `S` is small (late entries in
  counting-process data, long survivors, late intervals) the terms keep
  their digits and their dependence on the linear predictor: on recurrent
  events in calendar time with a frailty, with `S(t0)` down to 1e-35 (the
  Julia implementation's golden `compat_survival_late_entry`), the clamped
  arithmetic gives a frailty precision of 49 where it is 1.04, and other
  fits in days and in years. Elsewhere only the last bits change: of the
  18 goldens with survival likelihoods, 16 move by at most 1e-5 sd. Two
  fits are path-sensitive, not tail effects: their θ optimiser's paths
  diverge from first-evaluation differences of about 1e-8, `joint_sre_weibull`
  (an INLAjoint shared-random-effects model with a Weibull baseline) at
  evaluation 10 of 138, ending at a mode 0.0094 higher in log posterior,
  with means moving by up to 0.05 sd, and `family_weibullsurv_cure` at
  evaluation 28 of 68, by up to 2e-4 sd. `fix/127` takes lognormalsurv's
  `log S` from Rmath's exact normal distribution function instead of the
  approximation `inla_cdf_normal_fast()`, whose tails are wrong (`S` 8.5%
  too small at 2 sd and 96% at 6 sd), as the Julia implementation does; it
  moves `family_lognormalsurv`'s means by 2.3e-3 sd. With `fix/126` alone the
  approximation's tails enter lognormalsurv's late entries in full (a
  precision of 10.3 where it is 2.5, in the golden
  `compat_survival_tails_lognormal`), so the two belong together.
  `fix/129` adds the Wishart prior's Jacobian (`iid2d` to `iid5d`,
  `intslope`) only with the prior, so that with `control.update` the
  update's density is the whole prior of the hyperparameters, as the Julia
  implementation has it. It changes only fits with `control.update` (or a
  joint prior) and such a model, `inla.cut()`'s within-group fits among
  them: the 30 conflict p-values of the BUGS example Rats (`iid2d` and a
  copy) move by up to 0.0043.
  `fix/128` (`iniparser_getline()` wrote a byte past its buffer for every
  line of `Model.ini` of `BUFSIZ` − 1 characters or more) changes no
  result: it stops the heap corruption that crashed `inla.run.many()`, and
  so INLAjoint's `predict()`, in about one run of three on macOS.
  `fix/132` (`mfunc_cgeneric()` asserted that the names of the other
  hyperparameters were set, which only `Qfunc_cgeneric()` did, so that
  with `internal.opt = FALSE`, which skips the timing runs that evaluate a
  precision first, every `cgeneric` model aborted) changes no result
  either: in the machine code only those two functions differ.
  `fix/131` takes all-Gaussian data's log posterior of the hyperparameters
  at the mode, the log density of the latent field and the data there
  (`fix/125`'s `GMRFLib_newton_log_density()`) minus the Gaussian
  approximation's, instead of from the likelihood's expansion about 0,
  whose terms cancel and whose constants come from a three-point
  difference with a fixed step, as the Julia implementation does (with
  `slm`'s documented "zero variance", e^25, the log marginal likelihood was
  off by 43 to 4340). The two are equal in exact arithmetic, so elsewhere
  the last digits change, and the θ optimiser carries them along its path:
  of the 111 goldens of the Julia implementation's tests that change (fits
  with Gaussian data, or computed from one), 89 move their posterior means
  by at most 1e-4 sd and five more by at most 7.4e-4 sd. The others' shifts
  come from their paths, from first evaluations of log π(θ | y) that differ
  by 1e-8 to 1e-4, and are not corrections: the improper posteriors of
  `compat_group_rw1_noconstr_iid_intercept` and `..._ar1_intercept` (an rw1
  without its constraint next to an intercept, posterior sds of order 1e6,
  improper by design) part at evaluations 3 and 5 and move their means by
  48 and 23 sd; pc.ar's fit in `prior_gaps`, whose partial
  autocorrelations sit at the PC prior's cusp at 0, where the Hessian has
  no limit, parts at evaluation 5 and moves its log marginal likelihood by
  1.5; M18's `latent_log1exp` (0.11), the fgn fits (`latent_fgn`,
  `bru_fgn`: up to 0.017), the copies of `latent_copy` (0.012) and
  inlabru's iterated fits move less. One shift is the fix's: intslope's
  update in `control_update_wishart`, whose precision of 1e8 made the
  expansion at 0 cancel, moves by 0.14 at its first evaluation.
  `fix/134` stops the Newton iterations for the latent mode at their
  rounding floor, where steps below 1e-7 (1 + max|x|) no longer shrink (or
  shrink so slowly that what remains is below that too), as the Julia
  implementation's exact numerics do; the rule's constants are theirs. A
  `tolerance.step` below the floor, as `inla.rerun()`'s 1e-10 for a field
  of a few thousand nodes or an INLAjoint model, ended the iterations as
  diverging and kept the trust region's damped approximation (on the
  American robins' Christmas Bird Counts with three SPDE fields, log
  π(θ | y) −73,520 at the mode for −33,408, and a rerun that did not end in
  20 minutes; it now takes 42 s). Iterations that reach their tolerance
  stop where they did, so no golden changes.
  `fix/136` takes the likelihoods' curvatures by five-point differences
  with a step of 1e-3 instead of 1e-4 (`step.len`'s default; the
  seven-point stencil keeps 5e-4), as the Julia implementation's
  R-INLA-compatible mode then does. The second difference multiplies the
  rounding of the log-likelihood's values by 16/(3 h²), and those values
  are rounded at the magnitude of the terms a likelihood adds, about
  y |η| for the negative binomial: for counts in the thousands log
  π(θ | y) varied by 1e-3 between evaluations at the same θ, and the θ
  search stopped short (3000 counts at fixed θ: the log marginal
  likelihood's spread over six starts 1e-9 from the mode is 3.2e-5, where
  it was 4.7e-3; the American robins' Christmas Bird Counts, to 69,519:
  0.09 below their mode in log posterior, where they were 0.33 below). The
  truncation error, about 0.17 (h/σ)⁴ of the curvature for a t likelihood
  with residual sd σ in the units of the predictor, is 2e-5 at σ = 0.01
  and 2e-3 at 0.003, where `step.len` should be set smaller. Gaussian data
  take a step of 1 and do not change; every other fit does. Of the 393
  goldens of the Julia implementation's tests that it changes, most move by
  the noise removed (medians of 1.6e-6 in the log marginal likelihood,
  1.8e-6 in θ̂ and 5e-7 sd in the means). Path-sensitive fits move more,
  from first evaluations of log π(θ | y) that differ by 1e-9 to 1e-6 and
  paths that part at evaluations 2 to 5, and their shifts are not
  corrections: INLAjoint's `joint_multi` (0.16 in the log marginal
  likelihood, 0.019 in θ̂), `joint_cv_cs` (0.031; its association
  copies' bimodal marginals move by up to 17 sd) and `joint_sre_weibull`
  (0.027, 0.037), a skew-normal with a vanishing iid effect of precision
  2e4 (0.43, 0.0086), egp (0.10), `family_iidlogitbeta_loga` and
  `family_weibullsurv_cure` (0.03), and ten more by 1.2e-3 to 0.012. The
  zero- and one-inflated "S" families start at a degenerate θ, where the
  latent mode sits at a logit of −17 and log π(θ | y) moves by up to 1.9
  with any change of the step; they end within 2.6e-3. Where the
  skew-normal and egp stop now, log π(θ | y) is higher than where they
  stopped, by 8.0e-4 and 2.7e-6. `fix/135` gives the 2diid model's second
  components the units' IDs, which `summary.random` read past the end of
  the locations; no fit changes.
  `fix/137` forms the VB correction of the means' Newton matrix, where it
  is updated (in the first `hessian.update` iterations, and where the
  steps grow), from the precision at that iteration's expected curvatures,
  the Hessian of the correction's objective, as the Julia implementation's
  exact numerics do in every iteration; it stayed the Gaussian
  approximation's precision at the mode, whose curvatures are, for a log
  link, exp(-v/2) times the expected ones, so that where the predictors'
  variances v are large the steps overshot, and the correction diverged
  or stopped at a wrong point (an integrated species distribution model:
  abandoned at 18 of 35 configurations, now made at all of them).
  `fix/139` drops a correction that has not converged in `iter.max`
  iterations, with a warning, where its test was never reached and the
  last iterate was kept. Every fit with a VB correction changes, after
  its θ stage, which does not: 542 fits in 388 of the Julia
  implementation's tests' goldens, by a median of 1.7e-5 sd in their
  latent means, the largest 0.013 sd for egp with a negative tail (whose
  correction was abandoned at five configurations and kept unconverged at
  three) and 0.012 sd for the gamma with an inverse link (one kept
  unconverged), and 0.07 sd where `compat_vb_options`' fit with
  `iter.max = 2` now drops its unconverged corrections. `fix/138` flags a
  compact CPO as a failure where the regularisation shapes its
  leave-one-out density (more than 1% of the density's mass where the
  regularisation is active or rises into it, or more than 2% of the
  Gaussian approximation without the observation cut off) and that
  approximation's CPO, GCPO's singleton groups', differs by more than 5%;
  the values are unchanged, and `inla.cpo()` (`fix/095`) refits them. In
  the goldens it adds 1,273 flags in 81 fits, and removes none.
  `fix/098` (the log
  densities of skew-corrected draws) and `fix/099` (`inla.1djmarginal()`) are on
  `fixes` although the two agree only up to their approximations: the Julia
  implementation evaluates the skew-normal exactly where R-INLA uses its
  spline tables and `sn::qsn()`'s solvers.

  `fixes` also has four follow-ups of topic branches that were amended
  since (the rank deficiency of a grouped `rw2diid` for `fix/036`,
  `fix/095`'s manual CPO in compact mode, which replaced its first
  version's switch to classic mode, `fix/003`'s lower bound of the
  tweedie series, which its first version still searched downwards from
  max(10, j*), above the largest term, so that for small y, p below about
  1.55 and a large phi it stopped at j = 5 and left out the terms j = 1..4:
  a log-density of -33.78 at y = 0.00023, mu = 0.55, p = 1.544, phi = 1.88,
  where it is 0.48, and `fix/074`'s guard where no value of a leave-one-out
  density is finite: with the NaN values dropped, where every value is NaN,
  the search from the right wrote a byte before its work array, found with
  Guard Malloc after the build with `fix/138` crashed in 4 of 40 runs of an
  improper rw1 model; no result changes), and, among the hrue/r-inla#130 items,
  the mode of a transformed marginal (item 15: `COMPUTE_MODE` took the
  vertex of a parabola through three quadrature points, 0.565 for the mode
  of exp(N(0, 1)) against exp(−1); the fix maximises the transformed
  density, as the Julia implementation does).

Bugs already fixed upstream have no topic branch.

## Building

`fixes` builds as R-INLA 26.11.21 does; the program built from it
(`Version_26.11.21-fixes`), with the R package of the same commit, is the
reference that the Julia implementation's tests compare with. For the
models that the fixed bugs do not affect it gives the official 26.11.21
program's results. Install the R package from `rinla/` (`package/` is
upstream's symlink-free copy, which is not updated here).
