# pseudogap-002 · Interacting symmetric pseudogap impurity

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Use the [symmetric Anderson impurity](../siam-002/#physical-problem) at
$U/D=0.1$, $\epsilon_d=-U/2$, zero field and zero chemical potential.
Replace the constant hybridization by the per-spin function

$$
\Gamma(\omega)=\Gamma_0|\omega/D|^r\Theta(D-|\omega|),\qquad r=1/4 .
$$

The host for impurity thermodynamics has the same power-law band.
For small $\Gamma_0$ the impurity retains a local moment. At symmetric
strong coupling it approaches the resonant-level fixed point. The
[limiting pairs](https://doi.org/10.1103/PhysRevB.70.214427)
$(S_{\rm imp},T\chi_{\rm imp})$ are $(\ln 2,1/4)$ and $(2r\ln 2,r/8)$.
The first and last hybridizations give $(0.69320,0.24809)$ and
$(0.34606,0.03128)$ at $T/D=10^{-10}$. Residual deviations include the
physical finite-temperature crossover.

## Flow reversal

Bracketing the sign change of $T\chi_{\rm imp}$ on cooling gives
$0.0288\lt\Gamma_0/D\lt 0.0290$ in **both finite-temperature windows**.
The primary values and absolute sensitivities are:

| $\Gamma_0/D$ | $T/D=10^{-6}$ | $10^{-8}$ | $10^{-10}$ |
|---:|---:|---:|---:|
| 0.0288 | 0.18548 ± 0.00013 | 0.18633 ± 0.00018 | 0.18825 ± 0.00031 |
| 0.0290 | 0.18303 ± 0.00013 | 0.18058 ± 0.00020 | 0.17448 ± 0.00038 |

Both drifts exceed the sums of the corresponding sensitivities. The
coarser mesh and reduced retention give the same adjacent grid points.
This bracket locates a finite-temperature separatrix; it is not an
error interval for the continuum zero-temperature critical coupling.

## Calculation

The [driver](../../packe/critical.py) uses the [power-law Wilson star](../pseudogap-001/#nrg-ljubljana)
with $p=1+r=5/4$, retaining intervals through $\max(80,2N_{\max})$.
The impurity hopping is $\sqrt{2D\Gamma_0/(\pi p)}$. Use `QS` and
the [matched-shell prescription](../CHAINS.md) with target
$\bar\beta=1.6$. The primary series keeps 800 multiplets at
$\Lambda=10^{1/3}$; `coarser` uses $10^{1/2}$ and `fewer` keeps 550
at the primary mesh. The sensitivity includes these changes and
the spread of twist-pair means. No separate shell-window shift was tested.

`thermo/S_imp` and `thermo/Tchi_imp` have shape $(8,20)$, with increasing
`bath/Gamma_0` and decreasing `thermo/T`. The `native` group is indexed
first by zero-based hybridization index. Use `id=pseudogap-002` in the
[reproduction commands](../CHAINS.md#reproduction). Supply
`Gamma_0 T S_imp Tchi_imp` in this same order for all 160 rows to
`python -m packe compare pseudogap-002 table.dat --atol 1e-8`.
