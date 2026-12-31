# fdasrvf (development version)

* `jointFPCA()` and `jointFPCAh()` choose the balance value `C` by the error of
  the reconstruction from a truncated basis. The previous criterion was
  evaluated without truncation, where it does not depend on `C`, so the result
  was arbitrary, changed when a constant was added to the functions, and could
  be negative. Results that use the default `C` change, including
  `joint_gauss_model()`, `bootTB()`/`pcaTB()`, the elastic PCR regressions and
  the elastic changepoint tests with joint fPCA.

* the principal directions (`f_pca`, `q_pca`) and plots of `jointFPCA()` and
  `jointFPCAh()` applied the phase variation in the wrong direction (features
  that move right in the data moved left). They now use the inverse warping
  functions, and those of `jointFPCAh()` include the mean phase, which was left
  out.

* `joint_gauss_model()` built the samples `ft` with the warping functions instead
  of their inverses, which reversed the link between amplitude and phase. `fs`,
  `gams` and `bootTB()` are not affected.

* consistency with fdasrvf_MATLAB and fdasrsf_python:
  - `f_to_srvf()` and `srvf_to_f()` use the not-a-knot interpolating cubic
    spline (as MATLAB's `spline`/`csapi` and scipy's `CubicSpline`) instead of
    the Forsythe-Malcolm-Moler spline. The two differed only near the ends;
    not-a-knot has the smaller derivative error there. The SRVFs, and so the
    alignments, change slightly near the endpoints. `srvf_to_f()` integrates
    the same spline exactly
  - `invertGamma()` interpolates with pchip (MATLAB's end-slope rule) instead
    of linearly, about 100x more accurate for smooth warps, and rescales the
    inverse to start at 0 and end at 1
  - `SqrtMean()` starts from the psi closest to the average, a point on the
    unit sphere, rather than from the average itself
  - `rgam()` builds warps as MATLAB does: the tangent vector has two Fourier
    terms and no constant term, on N points, with no projection. The warps
    are no longer re-centred on the identity by default; the new argument
    `center = TRUE` keeps the old re-centring. Random warps for a given seed
    differ from earlier versions. `sigma` is the standard deviation of the
    Fourier coefficients

# fdasrvf 2.6.0

* ported from MATLAB fdasrvf 3.7.X: new elastic functional statistical
  process control (Tucker, 2016). `fdaspc()` fits PCA-based monitoring models
  to `time_warping()` output, one for amplitude (vertical fPCA) and one for
  phase (horizontal fPCA on the shooting vectors), with the Hotelling T^2
  limit (`t2limit = "standard"` or `"book"`) and the SPE limit of the Box
  chi-square approximation (Ge and Song, 2013, Eqs. 2.3-2.8). By default the
  limits are fit to the training functions re-aligned with `align_new()`, the
  same path used for new data. `spc_monitor()` aligns new functions to the
  template and returns their scores, T^2, SPE, alarms and per-time-point
  contributions; `plot.fdaspc()` draws the control charts and
  `plot_contrib()` the contributions of one monitored function

* ported from MATLAB fdasrvf 3.7.X: new `dpmeans_align()`, elastic DP-means
  clustering and alignment of functions (Kulis and Jordan, 2012). A function
  farther than `lambda` from every template opens a new cluster that later
  functions in the same pass can join, so the number of clusters is learned
  from the data. Each pass normalizes the warps within each cluster and
  updates the templates as Karcher means of the aligned SRVFs; empty clusters
  are dropped. The objective is the sum of squared elastic distances plus
  `lambda^2` times the number of clusters, with a relative stopping rule. The
  alignment penalty (`lambda_align`) is separate from the cluster penalty,
  and `lambda = NA` (the default) picks it from a k-means++ seeding
* ported from MATLAB fdasrvf 3.7.X: new `plot_mcmc()` for the Bayesian
  alignments (`time_warping_bayes()` and `time_warping_bayes_infHMC()`):
  traces of sigma and the log-likelihood with the burn-in marked, the
  posterior and autocorrelation (with effective sample size) of sigma, the
  running acceptance rate, proposals and acceptance by pCN step (pCN) or the
  HMC step size of each function (infHMC), traces of each function's warping
  coefficient norm, the posterior template with a 95% credible band and the
  posterior warping functions with 95% credible bands. `plot.fdawarp()` calls
  it when the `mcmc` component is filled in; `mcmc` now also stores `burnin`
  and `iter` (and for pCN `logl`, `extrainfo` and `zpcn`)
* `kmeans_align()` (ported from MATLAB fdasrvf 3.7.X): smooths the data before
  taking the initial templates, returns the inverse Karcher mean warp of each
  cluster as `gamI`, and builds the univariate mean templates in function
  space from the SRVF templates so the two stay consistent
* `plot.fdakma()` now accepts the 1 x M x K template arrays returned by
  `kmeans_align()` and `dpmeans_align()`

* ported from MATLAB fdasrvf 3.7.X (PR #33): new `pair_align_functions_infHMC()`,
  pairwise Bayesian alignment with infinite-dimensional Hamiltonian Monte Carlo
  (Tucker, Shand and Chowdhary, 2021), which samples the warping coefficients
  with the preconditioned HMC of Beskos et al. (2011) using an exact
  likelihood gradient, draws the latent functions from Gaussian process
  priors, and draws the SRVF model variance, the measurement error variances
  and the Gaussian process variances and length scales. Warps use either the
  shooting vector (`warp_rep = "shooting"`, `|v| < pi` enforced) or the
  centered log-derivative (`warp_rep = "clr"`, the h-transform). The first
  chain starts at the elastic (DP) alignment of the smoothed functions
  (`init = "dp"`) and step sizes are adapted by dual averaging during burn-in
  (Hoffman and Gelman, 2014). On `simu_data` it accepts about 0.7 of the warp
  proposals and its posterior-mean warp is within 0.04 of DP's, in under a
  second for 1000 iterations
* ported from MATLAB fdasrvf 3.7.X (PR #33): new `time_warping_bayes_infHMC()`,
  Bayesian group-wise alignment with per-curve infinite-dimensional HMC on the
  warping coefficients (all curves updated in one batched step), conjugate
  Gibbs draws of the B-spline template and the noise variance, initialization
  from the elastic (DP) Karcher mean, and the centering constraint (Karcher
  mean of warps = identity) imposed every `ncenter` iterations. It returns an
  `fdawarp` object with an extra `mcmc` component. On `simu_data` its
  posterior-mean warps are within 0.002 (mean absolute) of DP's
* ported from MATLAB fdasrvf 3.7.X: new `time_warping_bayes()`, Bayesian
  group-wise alignment with the Z-mixture pCN algorithm (Lu, Herbei and
  Kurtek, 2017), the group counterpart of `pair_align_functions_expomap()`.
  It returns an `fdawarp` object with an extra `mcmc` component
* new internal helpers shared by the Bayesian HMC samplers: `bayes_warp_geom()`
  (negative log-likelihood and exact gradient of a warp in SRVF space, with
  the compiled kernel `bayes_warp_geom_c()`), `bayes_warp_basis()`,
  `bayes_coef_to_gam()`, `bayes_gam_to_coef()`, `infhmc_step()`,
  `infhmc_step_batch()`, `dual_avg_step()` and `create_basismatrix()`

* ported from MATLAB fdasrvf 3.7.X: `optimum.reparam(method = "RBFGS")` is now
  as accurate as `"DP"`: on random function pairs its median amplitude
  distance is 0.94-0.99x `"DP"`'s and at most 1.05x (it stopped in local
  minima, up to 3x), at about `"DP"`'s run time for 101 points and 3x and 9x
  less for 201 and 401 points. It starts from a `"DP"` warp on a coarse grid
  of at most 101 points and refines it on the SRVFs resampled `scl` times
  finer (`scl` now applies to `"RBFGS"` as well as `"DPo"`); with
  `lambda > 0` it also starts from the identity and keeps the lower cost, and
  with `lambda = 0` it keeps the `"DP"` start when the refined warp fits worse
  on the original grid. MATLAB's coarse grid of 51 points and keeping the
  refined warp left the worst pairs at up to 1.2x `"DP"`'s distance. In the RBFGS solver the SRVFs
  are scaled to unit L2 rather than Euclidean norm, so the gradient-norm
  stopping test no longer loosens with the grid size (`lam` is rescaled so it
  weighs the penalty as before), and `q2` is warped from the original by the
  accumulated warping each step, so interpolation error no longer accumulates.
  The internal `rlbfgs()` takes an optional starting warp `gam0` and returns
  a list with the warp `gam` and `info` = (iterations, stop reason, cost,
  gradient norm)
* ported from MATLAB fdasrvf 3.7.X: the RBFGS solver now follows Huang,
  Gallivan, Srivastava and Absil, "Riemannian optimization for registration
  of curves in elastic shape analysis", for the warping alone (no rotation or
  shift). It optimizes l = sqrt(gamma') on the unit sphere of L2[0,1] with
  limited-memory RBFGS, taking steps along the exponential map and moving the
  stored BFGS pairs by parallel translation. The cost is
  ||q1 - q2(gamma) l||^2 plus the penalty plus the paper's barrier
  B(l) = int (l^2 + 1/l^2) sqrt(1 + l^4), weighted by 1/100 and cut by 0.8
  each iteration; `q2` is a natural cubic spline and the gradient
  differentiates the discretised cost exactly (the old continuum gradient was
  not a descent direction at warps with kinks, so the solver stalled). It
  stops when the relative change of the cost stays below 1e-3 for more than
  5 iterations after at least 10 (new stop reason 4 in `rlbfgs()`'s `info`).
  `optimum.reparam(method = "RBFGS")` now refines the coarse `"DP"` warp on
  SRVFs resampled linearly rather than by a spline, starting, as MATLAB and
  the paper do, from a `"DP"` warp on a coarse grid of at most 51 points
  (was 101). On `"DP"`'s own objective its median cost is 0.98x `"DP"`'s on
  random function pairs and 0.86x on consecutive `growth_vel` pairs, at about
  0.5x `"DP"`'s run time for 101 points and 0.16x for 201. From the coarse
  start it can land in a different minimum: up to 1.4x `"DP"`'s cost on
  random three-bump pairs (a 101 point start kept that to 1.03x at 2.3x the
  run time)

# fdasrvf 2.5.1
* ported from MATLAB fdasrvf 3.7.X: new `classify()` for `ampbox` and `phbox`
  objects aligns new functions to the fitted template (new `align_new()` for
  `fdawarp` objects) and reports their distance to the median, boxplot region
  (50%, `1 - alpha`, within whiskers, outlier) and quartile side. The boxplot
  statistics now also store `alpha`, the whisker scale (`ka`/`kp`), the region
  edges `r50`, `ralpha` and `whisker_dis`, and the alignment `template`
* `f_to_srvf()` gains a `smooth` argument (default `FALSE`; `TRUE` uses a
  smoothing spline) and `optimum.reparam()` gains a `scl` argument for
  `method = "DPo"` (see below)
* ported from MATLAB fdasrvf 3.7.X: `optimum.reparam(method = "DPo")`
  (`DPQ`, also used for curves) resamples the SRVFs three times finer for its
  cost (new `scl` argument, default `3`; `scl = 1` uses the original grid and
  matches MATLAB `DP1` and Python `DP` to machine precision) and interpolates
  `q2` linearly instead of rounding to the nearest grid point, so warps are
  less jagged and fit better. The previous hard-coded 5x upsampling is gone
* `optimum.reparam(method = "DP")` (`DPQ2`) now integrates the SRVFs as linear
  between samples (previously piecewise constant, last sample ignored) and
  `nbhd_dim` defaults to `10` (was `7`), here and in the curve alignment code;
  it now fits as well as `"DPo"`
* both DP solvers skip path segments whose source already costs at least the
  best candidate (the segment cost is nonnegative for `lambda >= 0`); results
  are unchanged and the DP runs about 1.5-2.9x faster
* `time_warping()` now finishes like MATLAB's `fdawarp.time_warping`: the
  final matching step's warpings are centered and the original data are warped
  once by them, so `fn` is exactly `f` composed with `warping_functions` (and
  `mqn` is the mean of `qn` for the mean). Previously `fn`/`qn` kept the
  previous iteration's alignment and `warping_functions` came from an extra
  alignment pass, so they disagreed by a few percent. `qun` now holds one
  relative template change per iteration. Results match MATLAB and Python
  `fdasrsf` on `simu_data` to about 1e-8
* `SqrtMeanInverse` now starts its Karcher-mean iteration from the `psi`
  closest to the pointwise mean, which lies on the unit sphere, rather than
  from the pointwise mean itself, matching the Python and MATLAB
  implementations (results change only at the level of the `1e-8` stopping
  tolerance)
* the `simu_warp` and `simu_warp_median` datasets are regenerated with the
  updated `time_warping()` and DP solvers
* `f_to_srvf` now differentiates the interpolating cubic spline and
  `srvf_to_f` integrates `q|q|` with a spline-corrected trapezoid rule instead
  of plain `cumtrapz`, so the round trip `f -> q -> f` is now `O(h^4)`
  accurate (previously `O(h^2)` and poor for oscillatory functions)
* the alignment, regression, PCA and boxplot code now computes SRVFs
  (`gradient.spline` with `smooth_data = FALSE`) and reconstructs functions
  from SRVFs (`cumtrapzmid`, mean/median function, boxplot quantiles) with the
  same cubic-spline derivative/integral, so the two directions are consistent
* less noisy warping maps and phase distances: `gam_to_psi` (and so
  `gam_to_v`) rescales `psi` to unit norm so it stays on the Hilbert sphere;
  `inv_exp_map` and `elastic.distance` compute the angle with `atan2` instead
  of `acos`, which was only accurate to ~1e-8 near zero. `gam_to_psi`,
  `gam_to_v` and `gam_to_h` now default to `smooth = FALSE`, and `gam_to_h`
  clamps `gamdot` at `eps` before the `log`
* amplitude and phase boxplots place each curve of the surface plot at its
  distance from the median (summing pairwise distances overshot it by the
  triangle inequality), and the amplitude boxplot swaps `Q1a`/`Q3a` when the
  quantile points away from its quartile, as the phase boxplot already did
* `kmeans_align(rotation = TRUE)` now applies the estimated rotation to the
  aligned curves instead of discarding it
* `elastic.mlpcr.regression` now uses the standard softmax in its
  multinomial logistic loss and gradient, so fitting, warping and prediction
  agree, and `predict` for these fits picks the class with the highest
  probability rather than the lowest
* curve shape functions no longer divide by zero on zero SRVF columns
  (`find_basis_normal`), return `NaN` distances when the inner product falls
  slightly below -1 (`inverse_exp`, `inverse_exp_coord`), or fail on
  (nearly) antipodal curves when parallel transporting
* `group_action_by_gamma` uses the correct grid spacing, and square roots of
  warping-function derivatives (e.g. in `SqrtMean` and the phase boxplot) are
  clamped at zero so small negative numerical derivatives no longer give
  `NaN`
* the macOS build now links the OpenMP runtime explicitly, fixing
  "symbol not found in flat namespace '___kmpc_for_static_fini'" when loading
  the package; a new `configure` script probes the toolchain and builds
  without OpenMP if no usable runtime is found (`src/Makevars` is now
  generated from `src/Makevars.in`)
* documentation regenerated with a newer roxygen2

# fdasrvf 2.5.0
* add `interparc` function for down-sampling closed curves
* fix penalties in rbfgs
* `optimum.reparam` now applies the selected penalty (`"none"`, `"roughness"`,
  `"l2gam"`, `"l2psi"`, `"geodesic"`) for the `"DP"` method as well
* harden the dynamic programming C code against bad inputs and failed
  allocations
* `time_warping` and `ppd` now accept every `optimum.reparam` penalty
  (`"roughness"`, `"l2gam"`, `"l2psi"`, `"geodesic"`, `"none"`);
  `penalty_method = "norm"`, which always failed with "invalid penalty
  selection", is now an alias for `"l2gam"`
* `pair_align_functions`, `multiple_align_functions`, `elastic.distance` and
  `elastic.depth` now also accept `pen = "norm"` as an alias for `"l2gam"`
  instead of failing with "invalid penalty selection", and document every
  `optimum.reparam` penalty
* `time_warping` and `ppd` no longer list `optim_method = "DP2"`: its
  coordinate-descent solver was removed from `optimum.reparam` in 2.1.2, so
  the option always failed partway through with "'arg' should be one of ...".
  It is now rejected up front; use `"DP"`, `"DPo"` or `"RBFGS"`. The
  `pair_align_functions` and `multiple_align_functions` docs no longer
  mention `"DP2"` either
* `predict` for `elastic.pcr.regression`, `elastic.lpcr.regression` and
  `elastic.mlpcr.regression` fits no longer fails when `newdata` is supplied;
  new functions are now aligned with the `lambda`, penalty and optimization
  method used by `time_warping`, which the `vertFPCA`, `horizFPCA` and
  `jointFPCA` predict methods now also honor
* `predict` for `jointFPCAh` fits no longer fails with "requires
  numeric/complex matrix/vector arguments": it now projects onto the
  horizontal basis stored in `U1` and computes `h` without smoothing, as
  `jointFPCAh` does
* `get_distance_matrix(scale = TRUE)` now compares the scaled curves; it
  ignored the scaling and returned all-zero distances
* `multivariate_karcher_mean` no longer fails with "object 'v' not found" when
  it converges on its first iteration, and the returned `qn`, `gamma`, `R` and
  `v` now all come from the same alignment step
* `predict` for `multivariate_pca` fits no longer fails; curves are aligned
  and mapped to the tangent space the same way `multivariate_karcher_mean`
  does for the fitted curves
* `v_to_curve` accepts a matrix of shooting vectors, one per column
* `ppd` chooses lambda from the persistent peaks again: the peak clustering
  always came back empty and the exact-match test never succeeded
* the phase boxplot uses the full energy, including the angle term, to pick
  the alpha quantiles, normalizes every shooting vector, and keeps the
  quantile curves, their SRSFs and indices together when it swaps them
* `bootTB` computes the phase tolerance bounds from the bootstrap samples
  rather than from the original warping functions
* `gauss_model(sort_samples = TRUE)` no longer fails with "the condition has
  length > 1", and `gauss_model` stores `gams` with one warping function per
  column, like `warping_functions`
* `kmeans_align` no longer fails when a cluster holds a single curve, and no
  longer swaps the curve and SRVF of multivariate medoid templates
* `elastic_ph_change_ff` uses `d` Monte Carlo draws as documented,
  `elastic_amp_change_ff` and `elastic_ph_change_ff` center the curve at the
  changepoint with the "before" mean, and `elastic_change_fpca` no longer fails
  when a single principal component is retained
* `jointFPCA(srvf = FALSE)` chooses `C` by comparing its reconstructions with
  the original functions rather than with their SRSFs
* `reparam_curve(method = "DPo")` returns the optimal rotation instead of
  `NULL`, and the `"DP"` method honours `mode`
* `pair_align_image` reads the width of the second image correctly and takes
  image gradients of non-square images without failing, using each axis's own
  spacing
* `curve_boxplot` no longer fails with "argument is of length zero" on
  `multivariate_karcher_mean` results, and with `scale = FALSE` it measures
  distances to the lower whisker from the lower whisker
* image registration: the Jacobian of 3-dimensional maps uses all three
  terms, the `"s"` basis uses the right frequency and axis, composing warps
  without the **interp** package no longer returns zeros, and
  `reparam_image` records the previous energy rather than an unset one when
  it rejects a step
* the `"SIMUL"` method of `optimum.reparam` interpolates correctly across
  several flat segments, and `"DPo"` falls back to `"DP"` whenever the two
  grids differ anywhere
* `time_warping` now stops once the template changes by less than 1%, as the
  Python and MATLAB implementations do, instead of as soon as the change
  shrinks; `qun` now includes the last value computed
* `align_fPCA` returns warping functions that match the aligned functions
* `function_group_warp_bayes` now iterates the Karcher mean of the warping
  functions instead of taking a single step
* `sample_shapes` follows the whole geodesic for closed curves, supports
  curves in more than two dimensions when `rotation = FALSE`, and keeps the
  sign of sampled rotation angles
* internal fixes: `warp_q_gamma` is defined once, fixing the regression
  helpers that passed its arguments in the other order; duplicate definitions
  of `gam_to_psi`, `psi_to_gam`, `l2_norm`, `inner_product` and `Enorm` were
  removed; several unexported helpers (`calc_j`, `calculate_variance`,
  `inverse_exp`, `curve_align_sub`, `karcher_calc`, `elastic.regression`,
  `elastic.logistic`) were corrected; a memory leak in the multinomial
  logistic warping code was fixed
* `pair_align_image` and `reparam_image` work again, for square and
  non-square images. With interp 1.1.6, whose `bicubic()` is an
  irregular-grid workaround, warping failed with "length of y0 and x0
  differs!" or returned `NA`s, and every warp other than the identity paired
  the wrong row and column coordinates. Images and warps are now
  interpolated with the package's own tensor-product cubic spline (as in the
  C++ q-map code): the identity warp reproduces the image exactly, and warps
  are no longer upsampled 8 times, so iterations take a fraction of a second
  instead of minutes. `interp` and `fields` are no longer used.
  `reparam_image` now also checks the updated warp, rather than the previous
  one, for folding

# fdasrvf 2.4.4
* expose PNS functions 

# fdasrvf 2.4.3
* bugfixes to ppd
* add `fasatPNSs2e`
* bugfixes to curve_functions.R (#63)

# fdasrvf 2.4.2
* added peak persistent diagram function `ppd`

# fdasrvf 2.4.1
* added principal nested spheres code
* added `horizFPNS` function
* fixed armadillo deprecated functions
* small bugfixes

# fdasrvf 2.4.0
* bugfixes
* removed `curve_karcher_mean` and `curve_srvf_align`
* renamed `curve_karcher_cov` to `multivariate_karcher_cov`
* renamed `curve_principal_direcions` to `multivariate_pca`
* added plotting method for `multivariate_karcher_mean`
* added project and plotting methods for `multivariate_pca`
* all curve functions are under `multivariate_karcher_mean` (#59)

# fdasrvf 2.3.6
* bugfixes

# fdasrvf 2.3.5
* bugfixes

# fdasrvf 2.3.4
* bugfixes

# fdasrvf 2.3.3
* bugfixes
* added verbose options throughout

# fdasrvf 2.3.2
* bugfixes
* add h representation of warping functions
* added h representation to jfpca

# fdasrvf 2.3.1
* fixes for ATLAS BLAS

# fdasrvf 2.3.0
* fixed scaling in `curve_karcher_mean`
* parallelized `curve_karcher_mean` and `curve_srvf_align`
* updated `sample_shapes` and created `curveboxplot` (#39)
* bugfixes (#38)
* improved distance matrix computation (#45)
* refactor karcher mean (#40 and #47)
* updated README (#50)
* updated plotting routines
* add  elastic changepoint functions`elastic_amp_change_ff`, `elastic_ph_change_ff`, and `elastic_change_fpca` 

# fdasrvf 2.2.0
* bugfixes
* added `curve_depth` function (#31)
* clarification of multivariate functional data (#31 and #32)
* expanded `calc_shape_dist` for different pre-shape spaces
* expanded curve functions for different pre-shape spaces
* added predict functions to fpca to project new samples onto basis

# fdasrvf 2.1.2
* add rlbfgs c++ code (#30)

# fdasrvf 2.1.1
* bugfixes (#27)

# fdasrvf 2.1.0
* added elastic change point functions
* exposed `SqrtMeanInverse` and `inv_exp_map` to global (#29)
* bugfixes

# fdasrvf 2.0.3

* exposed lam to curve functions
* added gamma to shooting vector conversion functions
* bugfixes

# fdasrvf 2.0.2

* added dynamic grid to DP method (#25)
* update outputs to curve functions (#26)
* extend exp_map to n-d curves (#27)
* bugfixes

# fdasrvf 2.0.1

* Added functionalities to `kmeans_align()` (#24). Specifically:

  - it gains the argument `use_verbose` which allows the user to suppress 
  information displayed in the console;
  - it includes a numeric vector storing the distances to corresponding center 
  for each curve in the output;
  - it is now possible to use the *medoid* as centroid type as an alternative to 
  the mean; the medoid is the most central curve among the existing curves.

* Further small improvements, documentation updates and improved code coverage 
(#23).

# fdasrvf 2.0.0

* Added multivariate kmeans (#18);
* Added additional penalties to warping and additional outputs exposed to 
`bootTB()` (#19);
* Switch from travis appveyor to GHA for CI and code coverage monitoring (#20);
* Bugfixes and documentation updates.

# fdasrvf 1.9.8
* bugfixes
* remove **akima** to **interp**

# fdasrvf 1.9.7
* bugfixes

# fdasrvf 1.9.6
* bugfixes

# fdasrvf 1.9.5
* refactor pf curve functions
* add curve karcher median
* bugfixes

# fdasrvf 1.9.4
* add elastic depth functions

# fdasrvf 1.9.3
* fix `gfortran` issues

# fdasrvf 1.9.2
* update `gropt` library

# fdasrvf 1.9.1
* Added tolerance bound functions

# fdasrvf 1.9.0
* Added elastic principal component regression functions

# fdasrvf 1.8.4
* centered rgam calculation
* fix bug in curve functions and image registration

# fdasrvf 1.8.3
* added bayesian alignment method by Y. Lu et. al
* added multiple functional alignment function
* bugfixes to curve alignment

# fdasrvf 1.8.2
* added objects for outputs of time_warping, boxplot, and pca functions
* added plot methods for the above objects
* added summary methods for the above objects
* added kmeans clustering and alignment based on Sangalli et al.
* multiple bugfixes

# fdasrvf 1.8.1
* fix boxplot functions documentation
* added quantile option
* updated surface plot for boxplot functions

# fdasrvf 1.8.0
* added phase and amplitude boxplot functions
* fixed issue with time_warping finding the median

# fdasrvf 1.7.1
* fix memory leaks in bayesian c code
* update SqrtMean calculation to have more numerical accuracy

# fdasrvf 1.7.0
* added a pair align function for 1-D data
* added bayesian alignment for 1-D functions

# fdasrvf 1.6.2
* updated curve functions to support R^n
* cleaned up curve function for loops

# fdasrvf 1.6.1
* bug fixes to curve functions

# fdasrvf 1.6.0
* added open and closed curve function (N-D)

# fdasrvf 1.5.2
* added image alignment functions and fix minor bugs

# fdasrvf 1.5.1
* added gropt optimization methods and alignment

# fdasrvf 1.5.0
* added simul optimization method for reparam

# fdasrvf 1.4.2
* Fixed gradient bug

# fdasrvf 1.4.1
* Fixed bug in doParallel for windows computers
* Fixed numerical issues for high lambda for no warping required

# fdasrvf 1.4
* Fixed memory leak in Dynamic Programming algorithm
* Updated random gamma generation to use a Fourier basis on the tangent space
* Changed over parallel support to doParallel
* Fixed documentation error

# fdasrvf 1.3
* Fixed numerical issues
* Updated documentation

# fdasrvf 1.2
* Changed SRVF calculation to use splines for derivatives
* Added control to the amount of warping via lambda to the time_warping function
* Fixed documentation bugs and minor bugs in horizontal PCA calculation

# fdasrvf 1.1
* Updated so the parallel functions are windows compatible and windows binary
can be compiled, now suggests doSNOW or doMC
* Added variance calculation to time_warping function

# fdasrvf 1.0
* Initial Version of Package
