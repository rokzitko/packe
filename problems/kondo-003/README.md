# kondo-003 · Exactly screened spin 1/2

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Use the [exchange Hamiltonian and scattering conventions](../kondo-002/#physical-problem)
with **one** channel, $J/D=0.4$, spin $S=1/2$, and no field or potential
scattering. The local orbital $f$ has flat density $\rho=1/(2D)$ per spin.
The impurity forms a singlet: $S_{\mathrm{imp}}(0)=0$ and
$T\chi_{\mathrm{imp}}\to0$. At particle-hole symmetry the phase shift
is $\pi/2$, so the single-electron amplitude is $-1$ and $Y\to1$.

| $T/D$ | $S_{\mathrm{imp}}$ | $T\chi_{\mathrm{imp}}$ | $\overline X$ | $\overline Y$ |
|---:|---:|---:|---:|---:|
| $10^{-3}$ | 0.20403 | 0.03309 | 0.08648 | 0.91383 |
| $10^{-6}$ | 0.0002411 | 0.00003666 | $1.32\times10^{-7}$ | 1.000003 |
| $10^{-9}$ | $2.41\times10^{-7}$ | $3.66\times10^{-8}$ | $1.32\times10^{-13}$ | 1.000004 |

At the last point the uncertainty of $\overline Y$ is 0.00020.
The tiny overshoot is numerical. Compare the logarithmically slow
[underscreened case](../kondo-004/) and the [two-channel case](../kondo-002/).

## Scattering

Use `QS` and the [matched-shell protocol](../CHAINS.md). For
$F^\dagger=[J\mathbf S\cdot\mathbf s,f^\dagger_\uparrow]$,
`spectral/X` and `spectral/Y` are $A_f/\rho$ and $\pi^2\rho A_F$
at $T/D=10^{-7}$ on `spectral/omega`. Each $A$ is a retarded
anticommutator density $-\mathop{\mathrm{Im}}G^R/\pi$. The native `O_f`
is $F/J$, so both its spectrum and its `specgt` integral require a factor
$J^2$. We check both seed integrals by direct diagonalization, with the
vertex obtained from the full commutator.

`transport/X,Y` are the thermal integrals against $-f'$ at `transport/T`,
computed independently of spectral broadening. The `native` groups contain
`gt_electron,gt_vertex` (temperature and integral, ordered by shell)
and the signed FDM weights `electron,vertex` (positive, then negative,
on `bins/energy_grid`). Average the two signs by particle-hole symmetry,
then use the [log-Gaussian kernel](../siam-003/#native-calculation)
at widths 0.20, 0.14 and 0.28. The FDM electron weight must integrate to
one within $10^{-10}$. No boundary value is imposed on the curves.

## Reproduction

Use the [common commands](../CHAINS.md#reproduction) with `id=kondo-003`.
For `python -m packe compare kondo-003 table.dat --atol 1e-8`, supply
all 18 rows `T S_imp Tchi_imp X Y` or `T X Y` in decreasing temperature
order, or all 21 rows `omega X Y` in increasing frequency order.
