# siam-003 · Single-particle dynamics and local spin response

Revision 2 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

The symmetric Anderson impurity of [siam-002](../siam-002/) has a narrow
Kondo resonance and much broader charge excitations. We give **real-axis**
estimates for two spectral densities and **finite-resolution** complex
values of the Green function and self-energy. The [noninteracting control](../rlm-001/)
tests the spectral procedure on the same band. No temperature, discretization
or broadening extrapolation enters the central values.

## Physical problem

Use the grand-canonical ensemble at $T/D=10^{-7}$, with zero field and
chemical potential, $k_B=\hbar=g\mu_B=1$. The hard half-bandwidth is $D=1$.
For $\sigma=\uparrow,\downarrow$ and $n_\sigma=d^\dagger_\sigma d_\sigma$,

```math
\begin{aligned}
H={}&\sum_{k\sigma}\epsilon_k c^\dagger_{k\sigma}c_{k\sigma}
 +\epsilon_d\sum_\sigma n_\sigma+U n_\uparrow n_\downarrow
 +\sum_{k\sigma}(V_k c^\dagger_{k\sigma}d_\sigma+\mathrm{H.c.}),
\\ \pi\sum_k |V_k|^2\delta(\omega-\epsilon_k)={}&\Gamma\,\Theta(D-|\omega|),\qquad
(\epsilon_d,U,\Gamma)/D=(-0.05,0.1,0.01).
\end{aligned}
```

The fermionic Green function $`\langle\!\langle a;b^\dagger\rangle\!\rangle_z`$
is the transform with $e^{izt}$ of
$`-i\Theta(t)\langle\{a(t),b^\dagger(0)\}\rangle`$.
Set $`G=\langle\!\langle d_\sigma;d_\sigma^\dagger\rangle\!\rangle`$.
The single-particle density $A(\omega)=-\mathop{\mathrm{Im}}G^R(\omega)/\pi$
is per spin. With $S_z=(n_\uparrow-n_\downarrow)/2$, define

```math
C^R(t)=-i\Theta(t)\langle[S_z(t),S_z(0)]\rangle,\qquad
B(\omega)=-\mathop{\mathrm{Im}} C^R(\omega)/\pi,\qquad
\chi_{\mathrm{loc}}=\int_0^{1/T}\langle S_z(\tau)S_z(0)\rangle\,d\tau.
```

$B$ is odd, with no Bose factor. The static response to a field on the
impurity uses the direct bosonic Matsubara result $-C(i\nu_0)$,
including degenerate transitions. The mean spin vanishes. The **uniform**
impurity susceptibility in `siam-002` includes the response of the band.

## Results

Each uncertainty $u$ is a pointwise absolute sensitivity estimate. The grid
starts at $50T$ because of the low-frequency error seen in the free control.

| $\omega/D$ | $DA$ | $u(DA)$ | $DB$ | $u(DB)$ |
|---:|---:|---:|---:|---:|
| $5\times10^{-6}$ | 31.77 | 1.15 | 2.47 | 0.20 |
| $10^{-4}$ | 30.55 | 1.27 | 45.24 | 2.60 |
| $5\times10^{-4}$ | 20.30 | 0.66 | 77.05 | 6.04 |
| 0.001 | 13.83 | 0.87 | 47.95 | 1.54 |
| 0.01 | 4.381 | 0.084 | 2.648 | 0.047 |
| 0.05 | 6.04 | 1.51 | 0.307 | 0.012 |
| 0.2 | 0.121 | 0.031 | 0.0421 | 0.0038 |

The static result is $D\chi_{\mathrm{loc}}=494.3$ with $u=4.6$. At the
lowest frequency $\pi\Gamma A=0.9980$, close to the symmetric Fermi-liquid
limit of one. The largest sampled $B$ occurs at $5\times10^{-4}D$.
The uncertainty around the Hubbard satellite is large: at $\omega=0.05D$
it is about 25% of the central spectral density. The grid does not determine
a precise peak position.

## Real-axis Dyson estimate

Revision 2 adds a second estimate of the per-spin density and a real-axis
self-energy. It uses the same native spectra as revision 1. Evaluate the
[improved estimator](https://doi.org/10.1103/PhysRevB.105.245132) below
on each twist, using retarded transforms of the **broadened** densities
of $G,F,I$. Invert Dyson's equation with the exact continuum hybridization
before averaging. This removes the direct broadening of the noninteracting
bath in the final inversion. At $U=0$ the inversion gives the exact
continuum result by construction, so that limit cannot calibrate its
error at $U\gt 0$.

| $\omega/D$ | $DA_{\rm Dyson}$ | $u(DA_{\rm Dyson})$ | $\Sigma^R/D$ | $u(\Sigma^R/D)$ |
|---:|---:|---:|---:|---:|
| 0.001 | 14.30 | 0.89 | $0.04045-0.00467i$ | 0.00098 |
| 0.04 | 5.87 | 0.30 | $0.08237-0.04306i$ | 0.00601 |
| 0.05 | 6.66 | 0.59 | $0.08353-0.03157i$ | 0.00608 |
| 0.06 | 5.70 | 0.53 | $0.08223-0.02356i$ | 0.00536 |
| 0.1 | 0.994 | 0.039 | $0.07336-0.00919i$ | 0.00188 |

At $0.05D$ the relative sensitivity drops from 25% to 8.8%. The
improvement is not uniform: near $0.002D$ the direct estimate is more
stable. The two estimates share the same bins. Agreement is a consistency
check rather than independent evidence of accuracy. Near zero frequency
the imaginary self-energy is smaller than the complex uncertainty.

For each bin substitute $x=e\exp(\alpha t+\alpha^2/4)$ in the Cauchy
transform of $K_\alpha(x,e)$. Its measure becomes
$e^{-t^2}dt/\sqrt{\pi}$. Integrate $(\omega\mp x)^{-1}$ on the line
$t=s-1.5i$ by 96-point Gauss–Hermite quadrature in $s$. This passes below
the positive-energy pole for the retarded prescription. Verify the imaginary
part against $-\pi K_\alpha(\omega,e)$ on the positive branch and zero on
the negative branch.

## Self-energy and resolution

Use $z=\omega+i\eta$, $\eta=0.3\omega$ at each positive frequency. Define
$b_\sigma=(n_{\bar\sigma}-1/2)d_\sigma$ and the auxiliary correlators
$`F=\langle\!\langle b_\sigma;d_\sigma^\dagger\rangle\!\rangle_z`$ and
$`I=\langle\!\langle b_\sigma;b_\sigma^\dagger\rangle\!\rangle_z`$.
For this real, reciprocal problem the two mixed correlators are equal
at the same $z$. The [two-equation-of-motion estimator](https://doi.org/10.1103/PhysRevB.105.245132)
in our convention is

$$
\Sigma(z)=U/2+U^2\left[I(z)-F(z)^2/G(z)\right].
$$

The square is complex, without conjugation. We include the Hartree term:
$G^{-1}=z-\epsilon_d-\Delta(z)-\Sigma(z)$ with
$\Delta=(\Gamma/\pi)\log[(z+D)/(z-D)]$.
For each twist evaluate all three Cauchy sums $\sum_j w_j/(z-e_j)$
directly from signed bin weights, form $\Sigma$, then average over twists.
This procedure uses no log-Gaussian broadening. In particular,
$-\mathop{\mathrm{Im}}G(z)/\pi$ differs from the real-axis $A(\omega)$.

| $\omega/D$ | $DG(z)$ | $u(DG)$ | $\Sigma(z)/D$ | $u(\Sigma/D)$ |
|---:|---:|---:|---:|---:|
| $10^{-4}$ | $13.34-92.33i$ | 2.87 | $0.04866-0.00052i$ | 0.00017 |
| 0.001 | $24.76-44.90i$ | 2.00 | $0.04187-0.00640i$ | 0.00090 |
| 0.01 | $7.85-15.60i$ | 0.62 | $0.03475-0.03680i$ | 0.00282 |
| 0.05 | $6.71-14.47i$ | 0.96 | $0.07269-0.03017i$ | 0.00276 |

The imaginary parts are negative throughout. At the lowest frequency
$-\mathop{\mathrm{Im}}\Sigma/D=2.16\times10^{-5}$, smaller than the complex
absolute uncertainty $2.53\times10^{-5}$. This value includes the imposed
resolution and cannot be interpreted as a real-axis decay rate.

## Native calculation

The [driver](../../packe/spectra.py) uses NRG Ljubljana with `QS` (charge
and spin), [Z discretization](https://doi.org/10.1103/PhysRevB.79.085106)
and [full-density-matrix NRG](https://doi.org/10.1103/PhysRevLett.99.076402).
There are eight twists $z_i=i/8$, $i=1,\ldots,8$, for each series.
The seed contains $d$ and $f_0$, coupled by $\sqrt{2D\Gamma/\pi}$.
The last site is $f_{N_{\max}}$. `keep` counts symmetry multiplets,
subject to `safeguard=1e-7`; the last shell retains all states.

| Series | $\Lambda$ | `keep` | $N_{\max}$ |
|---|---:|---:|---:|
| `primary` | $10^{1/4}$ | 800 | 72 |
| `coarser` | $10^{1/3}$ | 800 | 54 |
| `fewer` | $10^{1/4}$ | 500 | 72 |

The [native operators](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/nrginit%2B%2B/models/observables.m)
are `A_d`, `B_d` and `sigma_d` for $d$, $b$ and the spin. The calculation
saves both signs at 500 bins per decade, with the native default trimming
thresholds $10^{-16}$. Individual FDM weights can be negative. We retain
them and project onto particle-hole parity: average the two signs for
$G,I$ and half-difference them for $F,C$. For real-axis densities only,
broaden each positive-energy bin at $e$ by

$$
K_\alpha(\omega,e)=\frac{1}{\sqrt{\pi}\alpha\omega}
\exp\left[-\left(\frac{\ln(\omega/e)}{\alpha}-\frac{\alpha}{4}\right)^2\right].
$$

This kernel preserves area and a constant density on the half-axis.
Use $\alpha=0.20$, with checks at $0.14$ and $0.28$. There is no
linear-frequency crossover on the reported grid.

Native collection checks the dimer thermodynamics. Offline verification
reconstructs the Wilson hoppings, checks total weights $1,0,1/4,0$ for
$G,F,I,C$ and compares binned Cauchy sums with direct Matsubara evaluations
at $\pi T,3\pi T$ for $G$ and $2\pi T$ for $C$. The positive spin weight
is compared with $\langle S_z^2\rangle=(1-\langle(n_d-1)^2\rangle)/4$,
where $n_d=n_\uparrow+n_\downarrow$. This last check is approximate:
the commutator omits elastic weight and the thermal occupation factor.

## Uncertainty

For any observable $Q$ denote the primary twist mean by $\bar Q$. Let
$d_z$ be half the absolute difference between the means at odd and even
twist indices. With all absolute values taken pointwise, define

$$
s(Q)=|\bar Q_{\mathrm{coarser}}-\bar Q|+|\bar Q_{\mathrm{fewer}}-\bar Q|+d_z
+\max_{\alpha=0.14,0.28}|\bar Q_\alpha-\bar Q|.
$$

All real-axis estimates use the width term. For $A,B$ report $u=2s$
following the [free calibration](../rlm-001/#nrg-ljubljana-calibration).
We retain the factor two as a sensitivity convention for $\Sigma^R$ and
$A_{\rm Dyson}$; for the latter also add the absolute change from
performing the Dyson inversion after the twist average. For the static
response $u=s$. For $G,\Sigma$ add to $s$ the discrepancy with the
continuum Dyson equation evaluated using the other twist-averaged quantity.
The largest discrepancies are 1.525 in $DG$ and 0.00192 in $\Sigma/D$.
The same discrepancy can reflect errors in either observable, the finite
mesh and noncommutation of inversion and averaging. These estimates have
no confidence level; a common bias can survive the tests.

## Data layout

| HDF5 path | Contents |
|---|---|
| `spectral/omega`, `spectral/A`, `spin/B` | 19 positive frequencies, per-spin and spin densities |
| `spectral/A_dyson`, `spectral/Sigma` | Real-rim Dyson estimate and retarded self-energy |
| `diagnostics/A_from_mean_Sigma` | Density from the mean real-rim self-energy |
| `resolved/eta`, `resolved/G`, `resolved/Sigma` | Resolution and complex response functions |
| `spin/chi_static` | Static local susceptibility at the spectral temperature |
| `uncertainty/<path>` | Estimated absolute error of each response |
| `convergence/<variant>/<path>` | Alternate means, `twist` for $d_z$, `sensitivity` for unscaled $s$ of $A,B$ |
| `diagnostics/G_dyson`, `diagnostics/Sigma_dyson` | Continuum Dyson reconstructions |
| `native/energy` | Common magnitude grid $10^{j/500}D$, $-6500\le j\le1500$ |
| `native/<series>/{dd,Bd,BB,spin}` | Integrated weights for $G,F,I,C$ by twist, sign ($+,-$) and magnitude; omitted bins are zero |
| `native/<series>/{xi,moment,mats_dd,mats_spin}` | Chain hoppings including the unused last coefficient, local moment, first two $\mathop{\mathrm{Im}}G$ and $-C$ Matsubara values |

The input SHA-256 covers the space-separated initializer command followed
by the exact `param` texts in series order and increasing twist. A separate
digest covers the native arrays, including signed bins outside the grid.

## Reproduction

Offline verification repeats all reductions from the archive:

```sh
python -m packe verify siam-003
```

For native calculations follow the [pinned build instructions](../kondo-001/#reproduction)
through the configure step, then:

```sh
cmake --build runs/build --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build/nrginit++:$PWD/runs/build/c++:$PATH"
python -m packe verify siam-003 --nrg --jobs 4 --report runs/siam-003-check.json
python -m packe generate siam-003 --jobs 4 --output runs/siam-003.h5
python -m packe verify siam-003 --reference runs/siam-003.h5
```

Replay checks each of the eight primary twists at absolute tolerance
$10^{-8}$ before averaging. Generation runs all 24 calculations. To reuse
a complete sweep, add `--from-runs` with its printed directory. The saved
revision 2 check reuses the independent primary replay from revision 1
via `verify --nrg --from-runs`, including the two new observables.

## Comparing another solver

Use increasing $\omega/D$ on all 19 points. Supply `omega A [B]` or
`omega A A_dyson ReSigma ImSigma` on the real rim, or
`omega eta ReG ImG [ReSigma ImSigma]` at the specified
resolution, in the units of the tables. The grid and resolution tolerances
are relative, $10^{-13}$. `--atol` applies to the real or complex values.

```sh
python -m packe compare siam-003 spectra.dat --atol 1e-8
python -m packe compare siam-003 resolved.dat --atol 1e-8
```
