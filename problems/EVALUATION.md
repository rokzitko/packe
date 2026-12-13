# Evaluating a reference value

The [catalogue](../README.md#catalogue) contains candidates. Each assessment
applies to a particular Hamiltonian, observable, normalization and **sampled
points**. A small uncertainty on one observable does not transfer to another.

```sh
python -m packe evaluate siam-003 --observable spectral/A_dyson
python -m packe evaluate sc-002 --observable levels/gap --json
python -m packe evaluate siam-005 --observable local/n_d
python -m packe audit
python -m packe audit --recompute
```

`audit` checks that the saved validation identifies the exact YAML and HDF5
files and agrees with the archived provenance. It also checks CT-HYB replica
hashes. `--recompute` repeats every reference calculation or reduction and
the offline CT-HYB comparisons. It checks the saved NRG study and CT-HYB
summaries against these reductions, allowing absolute roundoff differences
up to $10^{-12}$ in floating-point diagnostics. Use the [test suite](../README.md#reproduce-the-reference)
for additional independent checks and `verify --nrg` for new native runs.

## Interpretation

| Label | Scope |
|---|---|
| `precision` | Analytic, quadrature or full diagonalization. The estimate concerns numerical precision at the stated parameters; consult the entry for truncation and independent checks. |
| `limit` | Analytical limiting value, e.g. a boundary condition or a Bethe-ansatz series. A missing uncertainty denotes an identity, not a measurement with zero error. |
| `estimate` | The measured absolute sensitivity $u$ is below $0.1\lvert Q\rvert$. Consult the value of $u$ before choosing a tolerance. |
| `coarse` | $0.1\lvert Q\rvert\le u\lt\lvert Q\rvert$. Useful for scales or signs when supported by the individual series. |
| `unresolved` | $\lvert Q\rvert\le u$. Do not infer a sign, finite residual or relative accuracy. |

The ten-percent division is a **display convention**, not an accuracy
guarantee. NRG sensitivities measure changes under the variations actually
performed. They are neither statistical intervals nor bounds on a shared
bias. For a complex value the estimate is absolute in the complex plane.
The [evaluator](../packe/evaluation.py) flags each component consistent
with zero, even when the magnitude is well resolved.

The JSON groups adjacent points only when their interpretation, numerical
category, external checks and control parameter agree. `scope` is the HDF5
path, optionally followed by `@start:stop` (zero-based, row-major, stop
excluded). `points` contains the sampled coordinate, value (real or a
real/imaginary pair) and absolute `u` for NRG estimates. Coordinates and
values use the HDF5 units. `max_u` summarizes the indicated range; for
precision checks it is the estimate for the entire stored dataset. Mesh
coordinates, state labels and supporting diagnostics are listed in the
entry notes rather than rated as separate observables.

## Choosing a comparison

* **Anderson spectra:** at $\omega/D=0.05$ the [Dyson density](siam-003/#real-axis-dyson-estimate)
  has 8.8% sensitivity versus 25% directly. At $0.002$ the direct density
  is more stable. Both use the same bins. The resolved propagator at
  $\eta/\omega=0.3$ answers a different question.
* **Screening:** the [mixed-valence charge](siam-005/) remains well
  determined where host subtraction obscures $T\chi_{\mathrm{imp}}$.
  The [CT-HYB checks](CTHYB.md) apply only to the listed observables at
  the two measured temperatures. Monte Carlo standard errors remain separate.
* **Scattering:** [FDM](kondo-005/) preserves electron weight better than
  [patching](kondo-002/). For the two-channel boundary condition use the
  unbroadened thermal integral. A small sum-rule defect is insufficient to
  establish a pointwise spectrum.
* **Transitions:** [sc-002](sc-002/) requires agreement of individual
  twists before assigning ground-state parity. [pseudogap-002](pseudogap-002/)
  brackets a finite-temperature change of flow. Neither bracket is a
  confidence interval for a continuum critical coupling.
