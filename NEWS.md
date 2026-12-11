# cusp 2.3.9

## Bug fixes

* Standard errors from `summary.cusp()` (and `vcov()`, `confint()`) were
  often `NaN`, depended on the starting values, and were too small. The
  normalising constant was integrated with `rel.tol = .Machine$double.eps^0.25`
  (the default of `integrate()`), which makes the log-likelihood piecewise
  smooth with small jumps; the finite-difference Hessian of `optim()` blew
  these up. The default tolerance of the integration is now
  `.Machine$double.eps^0.75`. Estimates are essentially unchanged; fitting
  takes about twice as long.

* `dcusp()` with vectors `alpha` and `beta` that were not in sorted order
  divided densities by the normalising constant of another observation.
  Model fitting with `cusp()` was not affected.
