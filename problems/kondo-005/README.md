# kondo-005 · Full-density-matrix two-channel scattering

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Use the [Hamiltonian, temperature and normalization of kondo-002](../kondo-002/#physical-problem).
There are two equivalent flat bands with $D=1$, $\rho=1/2$ per spin and
channel, $J=0.4$, $S=1/2$, no field or potential scattering, and
$T/D=10^{-7}$. This entry uses [FDM-NRG](https://doi.org/10.1103/PhysRevLett.99.076402)
instead of the patched kept-state spectrum. It also supplies the retarded
local-electron and exchange-vertex propagators at a specified resolution.

## What is resolved

| $\omega/D$ | $X$ | $u(X)$ | $Y$ | $u(Y)$ | Patched $Y$ | Patched $u(Y)$ |
|---:|---:|---:|---:|---:|---:|---:|
| $10^{-6}$ | 0.472 | 0.082 | 0.462 | 0.045 | 0.498 | 0.013 |
| 0.01 | 0.707 | 0.068 | 0.270 | 0.027 | 0.321 | 0.102 |
| 0.05 | 0.813 | 0.077 | 0.166 | 0.013 | 0.196 | 0.074 |
| 0.2 | 0.897 | 0.076 | 0.108 | 0.009 | 0.129 | 0.060 |

Over 24 runs the largest electron sum-rule defect is $2.30\times10^{-12}$,
compared with 6.91% for the [patched calculation](../kondo-002/#results).
The estimated absolute sensitivity decreases at 19 of 21 frequencies
for $Y$ and 10 of 21 for $X$. The two calculations agree within their
summed sensitivities at all sampled points. This test does not bound
a common error.

At the lowest frequency $X+Y=0.934$ and the finer mesh at fixed retention
gives 0.818. The accurate integrated weight does not ensure the correct
low-energy line shape. Use the [unbroadened thermal averages](../kondo-002/#boundary-condition)
for the half-unitary limit. None of these curves is normalized to that limit.

The [verification report](validation.json) also reduces the `specgt`
tables on the same 18 physical temperatures as `kondo-002`. These sums
use **kept states**, independently of the FDM spectral calculation.
At $T/D=10^{-9}$ the primary values are $\overline X=0.472\pm0.101$ and
$\overline Y=0.467\pm0.066$. On the finer mesh they fall to 0.379 and
0.410. The cold sum of 0.939 on the primary mesh exposes truncation
effects despite the FDM sum rule. Both curves agree with `kondo-002` at
all 18 points within the sums of the two sensitivity estimates. The
`study.shell_transport` arrays are diagnostics, with the matched-pair
spread and mesh and retention shifts; no separate window variation was made.

## Calculation

The [driver](../../packe/twochannel.py) uses NRG Ljubljana with `ISO`
symmetry and `dsyev`. Project a local orbital onto the singly occupied
subspace to represent the impurity spin. The native electron is `A_f`;
`O_f` is the commutator of $\mathbf S\cdot\mathbf s_1$ with its creation
operator, **without** $J$. Check both thermal integrals against the
independent 32-state spin-ket trace at the seed, then use

$$
X=2A_f,\qquad Y=\frac{\pi^2}{2}J^2 A_{O_f}.
$$

Average positive and negative bin weights and use the
[log-Gaussian kernel](../siam-003/#native-calculation) at $\alpha=0.30$.
The [eight twists and sensitivity prescription](../CHAINS.md) use
320 multiplets at $\Lambda=10^{1/2}$ (primary), 320 at $10^{1/3}$,
230 at $10^{1/2}$, and widths 0.22 and 0.40 on the primary mesh.
Target $\bar\beta=1.8$. The shell tables under `native` diagnose the seed
and chain; the spectra use the fixed physical temperature. The two
rows of each `electron` and `vertex` array give the native positive
and negative masses on `bins/energy_grid` before the $J^2$ conversion.

For $z=\omega+0.3i\omega$ sum the signed-frequency Cauchy transforms
directly without broadening. `resolved/G_f` and `resolved/T_matrix` are
$G_f(z)$ and $\mathcal T(z)=J^2 G_{O_f}(z)$, in $1/D$ and $D$ respectively.
For the continuum they obey

$$
G_f=g+g^2\mathcal T,\qquad g(z)=\frac{1}{2D}\log\frac{z+D}{z-D}.
$$

The maximum residual in $DG_f$ is 0.103. Add the absolute difference
from the reconstruction via the other correlator to each complex
uncertainty. These estimates include no broadening variation.

Use `id=kondo-005` in the [reproduction commands](../CHAINS.md#reproduction).
For `python -m packe compare kondo-005 table.dat --atol 1e-8`, supply
`omega X Y` or `omega eta ReG_f ImG_f ReT ImT` in increasing frequency order.
