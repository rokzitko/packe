# kondo-002 · Single-particle scattering in the two-channel Kondo model

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

At the overscreened fixed point, the amplitude for an incoming electron
to emerge as a single electron vanishes. The scattering cross section does
not vanish. This entry tests the half-unitary T-matrix limit independently
of the [residual entropy](../kondo-001/) of the same model.

## Physical problem

For two independent channels $a=1,2$ and $\sigma=\uparrow,\downarrow$,

```math
\begin{aligned}
H&=\sum_{ak\sigma}\epsilon_k c^\dagger_{ak\sigma}c_{ak\sigma}+H_K,\qquad
H_K=J\sum_a \mathbf S\cdot\mathbf s_a,
\\ \mathbf s_a&=\frac12\sum_{\sigma\sigma'} f^\dagger_{a\sigma}
\boldsymbol{\sigma}_{\sigma\sigma'} f_{a\sigma'},\qquad
f_{a\sigma}=\sum_k u_k c_{ak\sigma}.
\end{aligned}
```

$\mathbf S^2=3/4$, $\boldsymbol{\sigma}$ are the Pauli matrices, and
$`\sum_k |u_k|^2\delta(\epsilon-\epsilon_k)=\rho\,\Theta(D-|\epsilon|)`$
with $\rho=1/(2D)$ **per spin and channel**. The local orbital $f$ is
normalized. Use $D=1$, $J/D=0.4$, hence $\rho J=0.2$, and $k_B=\hbar=1$.
The ensemble is grand canonical at zero chemical potential and field.
There is no potential scattering or channel mixing.

## Normalization

Suppress the channel index and select spin up. For the exchange vertex,

$$
F^\dagger=[H_K,f^\dagger_\uparrow]
=\frac{J}{2}\left(S_z f^\dagger_\uparrow+S^+ f^\dagger_\downarrow\right).
$$

Use the retarded anticommutator Green function
$`G_O^R(t)=-i\Theta(t)\langle\{O(t),O^\dagger(0)\}\rangle`$ with transform
$e^{i\omega t}$ and $A_O=-\mathop{\mathrm{Im}}G_O^R/\pi$.
The static spin term vanishes at zero field, so the equation of motion gives
$\mathcal T^R=G_F^R$. The two dimensionless observables are

```math
X(\omega,T)=A_f(\omega,T)/\rho,\qquad
Y(\omega,T)=\pi^2\rho A_F(\omega,T)=-\pi\rho\,\mathop{\mathrm{Im}}\mathcal T^R(\omega,T).
```

In particular, $A_F$ has units of energy. The native `T_imp` operator
already includes $J/2$. Multiplying its spectrum by an additional exchange
factor would give an incorrect scattering rate.

The real-axis spectra use $T/D=10^{-7}$ and 21 positive frequencies.
Separately, at $T_j/D=10^{-j/2}$, $j=1,\ldots,18$, we give the
**thermal averages**

```math
\overline Q(T)=\int_{-\infty}^{\infty}
\frac{Q(\omega,T)}{4T\cosh^2(\omega/2T)}\,d\omega,\qquad Q=X,Y.
```

These are evaluated directly at each temperature without broadening.
They are neither samples of the spectrum at $\omega=T$ nor integrals
of the single fixed-temperature curve.

## Boundary condition

At zero energy and temperature the free local propagator is $g=-i\pi\rho$.
By particle-hole symmetry $\mathcal T^R$ is purely imaginary there.
From $G_f^R=g+g^2\mathcal T^R$ and
$\mathcal S^{(1)}=1-2\pi i\rho\mathcal T^R$, it follows that
$X+Y=1$ and $\mathcal S^{(1)}=1-2Y$ in this limit.
For spin $S$ and $k$ equivalent channels with $0\lt 2S\lt k$,
[boundary conformal field theory](https://arxiv.org/abs/cond-mat/9512099)
gives

$$
\mathcal S^{(1)}=
\frac{\cos[(2S+1)\pi/(k+2)]}{\cos[\pi/(k+2)]}.
$$

Here $k=2$, $S=1/2$, so $\mathcal S^{(1)}=0$ and $X=Y=1/2$ exactly.
This is a one-electron matrix element of the full scattering operator.
Its zero is consistent with many-body unitarity. At finite $T$ we use
$1-2\overline Y$ only as a **diagnostic** for the approach to the limit.
Neither spectral density is fitted or rescaled to impose this result.

## Results

The most precise test of the half-unitary limit is the thermal average.
The uncertainties $u$ below measure sensitivity to the numerical settings.

| $T/D$ | $\overline X$ | $u(\overline X)$ | $\overline Y$ | $u(\overline Y)$ |
|---:|---:|---:|---:|---:|
| $10^{-0.5}$ | 0.8644 | 0.0620 | 0.08470 | 0.00506 |
| $10^{-3}$ | 0.59535 | 0.00155 | 0.40484 | 0.00183 |
| $10^{-6}$ | 0.50260 | 0.00093 | 0.49746 | 0.00044 |
| $10^{-7}$ | 0.50083 | 0.00099 | 0.49923 | 0.00057 |
| $10^{-8}$ | 0.50027 | 0.00107 | 0.49979 | 0.00067 |
| $10^{-9}$ | 0.50009 | 0.00115 | 0.49997 | 0.00077 |

At $T/D=10^{-9}$ the eight individual $\overline Y$ estimates range from
0.47713 to 0.52297. Pairing opposite parities at this **same temperature**
and averaging gives $\overline Y=0.4999652$ and $\overline X=0.5000907$.
Thus $1-2\overline Y=6.96\times10^{-5}$ and the sum differs from one by
$5.59\times10^{-5}$. These residuals measure agreement with the boundary
condition, not the numerical uncertainty. The estimated uncertainty of
$1-2\overline Y$ is $0.00153$. Its sign changes across the four series.

The leading correction at two channels is proportional to $\sqrt{T}$.
A difference ratio removes a constant offset from the late-shell limit:
for $y(t)=\overline Y(tD)$ the primary data give

$$
\log_{10}\frac{y(10^{-7})-y(10^{-6})}{y(10^{-8})-y(10^{-7})}
=0.5011.
$$

This tests the approach to the fixed point without setting the intercept
to $1/2$. The [tests](../../tests/test_spectra.py) also check the
high-temperature exchange-vertex normalization on the isolated seed:
$`4T\int A_F(-f')\,d\omega\to3J^2/16`$.

The **frequency dependence** is less well resolved:

| $\omega/D$ at $T/D=10^{-7}$ | $X$ | $u(X)$ | $Y$ | $u(Y)$ |
|---:|---:|---:|---:|---:|
| $10^{-6}$ | 0.502 | 0.014 | 0.498 | 0.013 |
| $5\times10^{-6}$ | 0.513 | 0.044 | 0.505 | 0.042 |
| $5\times10^{-4}$ | 0.555 | 0.051 | 0.471 | 0.055 |
| 0.005 | 0.656 | 0.092 | 0.378 | 0.113 |
| 0.02 | 0.739 | 0.162 | 0.262 | 0.086 |
| 0.2 | 0.864 | 0.188 | 0.129 | 0.060 |

The small overshoot of $Y$ above $1/2$ at some frequencies is within
the estimated uncertainty. The largest single-twist defect in the
patched sum rule $`\int A_f\,d\omega=1`$ is 3.50% on the primary mesh
and 6.91% on the finer mesh with the lower energy cutoff. The spectra
are useful for the crossover scale; the thermal data provide a more
stringent normalization test.
The [FDM calculation](../kondo-005/) on the same grid gives a second
estimate of both spectra and a complex T-matrix at fixed resolution.

## Native calculation

The [calculation](../../packe/spectra.py) uses NRG Ljubljana with
`instantiate --sp2k-kondo`, `SP2KSU2` symmetry, `jz=jperp=0.4`,
Z discretization and twists $z_i=i/8$, $i=1,\ldots,8$. The two Wilson
chains grow simultaneously. The density for this discretization is
$1/(2D)$: at low energy each positive star weight divided by its
representative energy and by $\ln\Lambda$ is $1/(2D)$.
The Yoshida density factor in the
[native benchmark](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/test/scientific/SP2K_SCATTERING.md)
would apply to a different discretization.

| Series | $\Lambda$ | `keepenergy` | Target $\bar\beta$ | `goodE` | Last site |
|---|---:|---:|---:|---:|---:|
| `primary` | $10^{1/2}$ | 14 | 1.8 | 1.6 | 37 |
| `finer` | $10^{1/3}$ | 10 | 1.8 | 1.6 | 54 |
| `fewer` | $10^{1/2}$ | 13 | 1.8 | 1.6 | 37 |
| `window` | $10^{1/2}$ | 14 | 2.3 | 2.0 | 36 |

`keepenergy` is in shell units, with `fixeps=1e-10` and `safeguard=1e-8`.
The 8000-multiplet ceiling must stay inactive. Collection checks the
[seed spectrum](../kondo-001/#uncertainty-and-independent-checks) including
spin and degeneracy. Verification reconstructs the chain hoppings.

**Thermal averages.** Use `specgt` for `f0-f0` and `T_imp-T_imp`.
Set `gtp` $=1/\bar\beta$ at each twist, using the
[matched-shell construction](../kondo-001/#numerical-procedure).
For $\Lambda=10^{1/m}$ and $c=(1-\Lambda^{-1})/\ln\Lambda$ choose the
integer $b$ nearest to $3-2z+2\log_\Lambda(c/\bar\beta_{\mathrm{target}})$.
Then $\bar\beta=c\Lambda^{(3-b)/2-z}$ puts shell $N=mj+b$ at $T_j$
without interpolation. The twists $z,z+1/2$ have equal $\bar\beta$
and opposite shell parity. Both parities are essential for the mean.

For shell energies $E_n$ relative to the ground state and partition
function $Z$, the integral of $A_O$ against $-f'$ is

$$
\sum_{mn}\frac{|\langle m|O^\dagger|n\rangle|^2}
 {TZ[\exp(E_m/T)+\exp(E_n/T)]}.
$$

We check both native transport sums at the seed against an independent
32-state Fock-space calculation of $H_K,f^\dagger,F^\dagger$.
At later shells the sums use the kept states and directly propagated
operators. Repeated projection can cause drift. We check the two
observables separately and their low-temperature sum, without normalizing
one by the other.

**Real-frequency spectra.** Use `specd` with `finite=true`. This is a
patched kept-state Lehmann calculation at a common physical temperature.
`NN1=true` combines adjacent shells; at shell scale $s_N$ the window
runs from `goodE` times $s_N$ to $\Lambda$ times that lower edge.
We keep the native bins (500 per decade), average the two frequency signs
and apply the [log-Gaussian kernel](../siam-003/#native-calculation)
with $\alpha=0.30$, checking $0.22$ and $0.40$. Patching need not
preserve the total electron weight. The thermal averages provide a separate
test that avoids patching and broadening.

## Uncertainty

For each curve let $q$ denote the eight-twist primary mean. Use

$$
u=|q_{\mathrm{finer}}-q|+|q_{\mathrm{fewer}}-q|
 +|q_{\mathrm{window}}-q|+d_z+d_\alpha .
$$

The finer mesh also lowers the energy cutoff. The window test changes
shell selection for thermal averages and patching for spectral densities.
For the former $d_z$ is the maximum absolute difference between an
opposite-parity pair mean and $q$, and $d_\alpha=0$. For spectra $d_z$
is half the absolute difference between odd- and even-index twist means,
and $d_\alpha$ is the larger absolute shift at the alternate widths.
These are empirical sensitivities, with no confidence level or bound on
common errors. The boundary test checks all four series at $10^{-9}D$,
requiring both $|\overline Y-1/2|$ and
$|\overline X+\overline Y-1|$ to be at most 0.01.

## Data layout

| HDF5 path | Contents |
|---|---|
| `spectral/omega`, `spectral/X`, `spectral/Y` | Fixed-temperature real-axis estimates |
| `transport/T`, `transport/X`, `transport/Y` | Thermal averages at 18 temperatures |
| `limits/S_one`, `limits/Y` | Exact zero-energy, zero-temperature limits |
| `uncertainty/<path>` | Estimated absolute errors of the four curves |
| `convergence/<variant>/<path>` | Alternate means, or $d_z$ for `twist` |
| `native/energy` | Positive bin magnitudes $10^{j/500}D$, $-6500\le j\le1500$ |
| `native/<series>/{electron,vertex}` | Integrated weights of $A_f,A_F$ by twist, sign ($+,-$) and magnitude |
| `native/<series>/{bath,exchange}` | Native transport temperature and integral of $A_f,A_F$ respectively, by twist and shell |
| `native/<series>/xi` | Common chain hoppings, including the unused last coefficient |

The input digest covers `instantiate --sp2k-kondo` followed by the
`param` texts in series order and increasing twist. The archive also
records a digest of all native arrays, including unused shells.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify kondo-002
```

Use the [pinned build with `SYM_MORE=ON`](../kondo-001/#reproduction)
and put `instantiate` and `nrg` on `PATH`. The first command checks all
eight primary twists before averaging, with replay tolerance $10^{-8}$.
The second runs all 32 calculations.

```sh
python -m packe verify kondo-002 --nrg --jobs 4 --report runs/kondo-002-check.json
python -m packe generate kondo-002 --jobs 4 --output runs/kondo-002.h5
python -m packe verify kondo-002 --reference runs/kondo-002.h5
```

To reanalyze a completed sweep, add `--from-runs` with the printed
directory to `generate` and choose a new output file.

## Comparing another solver

Give all 21 spectral rows as `omega X Y` in increasing frequency order,
or all 18 thermal averages as `T X Y` in decreasing temperature order.
Use $D=1$, omit the separate exact limits and keep the per-spin,
per-channel normalization. The grid tolerance is relative, $10^{-13}$.

```sh
python -m packe compare kondo-002 scattering.dat --atol 1e-8
python -m packe compare kondo-002 transport.dat --atol 1e-8
```
