# kondo-004 · Underscreened spin 1

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Take the [one-channel problem](../kondo-003/) with impurity spin $S=1$
instead of $1/2$. The isotropic exchange is $J/D=0.4$, the flat density
per spin is $1/(2D)$ and field and potential scattering vanish. One
channel screens only half a unit of spin. A residual spin $1/2$ gives
$S_{\mathrm{imp}}\to\ln 2$ and $T\chi_{\mathrm{imp}}\to1/4$.
The single-particle scattering still reaches the unitary limit.
The residual ferromagnetic coupling flows logarithmically to zero
([Mehta et al.](https://doi.org/10.1103/PhysRevB.72.014430)).

| $T/D$ | $S_{\mathrm{imp}}$ | $T\chi_{\mathrm{imp}}$ | $\overline X$ | $\overline Y$ |
|---:|---:|---:|---:|---:|
| $10^{-3}$ | 0.79513 | 0.33921 | 0.15281 | 0.84739 |
| $10^{-6}$ | 0.69677 | 0.27543 | 0.01734 | 0.98272 |
| $10^{-9}$ | 0.69374 | 0.26473 | 0.00614 | 0.99391 |

At the last point the estimated errors in $T\chi_{\mathrm{imp}}$ and
$\overline Y$ are 0.000006 and 0.00030. The differences from their
zero-temperature limits are much larger. These are finite-temperature
estimates; `limits/` stores separate analytical limits.

The [spectral conventions, uncertainties and comparison columns](../kondo-003/#scattering)
apply here too, with a 12-state seed. Use `id=kondo-004` in the
[reproduction commands](../CHAINS.md#reproduction).
