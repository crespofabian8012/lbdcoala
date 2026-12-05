# Changes

## 1.0.0

* `BirthDeathCoalescentTreePrior`: added the missing closing brace (the file did
  not compile).
* `ErrorModel.restore()`: the stored error matrix was the same array that
  `setupErrorMatrix()` refills, so after a rejected change of δ or ε the matrix
  kept the rejected values. It is now rebuilt from the restored parameters.
* `TreeLikelihoodWithError`: tip partials were computed once, at
  initialisation, and never updated when δ or ε changed. The lazy update of
  `TreeLikelihoodWithErrorFast` now lives in the base class;
  `TreeLikelihoodWithErrorFast` is kept as an alias for existing XML files.
* `SimulatorParameterConverter` and `GT16ErrorModel` documentation: the error
  rate conversion is ε ≈ 2G (was 4G), and the relative errors of the δ/2
  approximation are 1.3%, 2.7%, 5.9% and 9.8% for d = 0.05, 0.10, 0.20, 0.30.
* Tests now exercise the classes (GT16, error model, LBD intensity, prior of T,
  tree likelihood) instead of copies of their formulas.
* Examples: removed the example using the legacy `lbdcoal.*` classes; fixed the
  LBD example (`K` as an attribute, `popSize` fixed at 0.5, Δ ~ Exponential(mean
  20), start values above the initial tree); added the configuration used in the
  preprint and simulated LBD data.
* Examples: sequences are now inline. The original examples loaded NEXUS files
  with `fileName=`, which BEAST 2.7's `Alignment` does not support (it read the
  attribute as a taxon named "fileName"). The tree operator `Uniform` is named
  by its full class, since `Uniform` was mapped to the uniform distribution.
  All three examples run on BEAST 2.7.7.
* Removed the legacy classes in `src/` (package `lbdcoal`), superseded by
  `src/main/java/lbdcoala/...`.
