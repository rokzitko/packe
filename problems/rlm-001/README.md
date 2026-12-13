# rlm-001 · A resonant level in a finite flat band

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

This is the $U=0$ control for [siam-003](../siam-003/). The local spectrum
is nearly Lorentzian, but the finite bandwidth shifts the resonance flanks
and produces two bound states. The spin spectrum vanishes linearly at low
frequency. It is particularly sensitive to errors in the small difference
between absorption and emission.

## Physical problem

Take $D=1$ as the energy unit, $k_B=\hbar=g\mu_B=1$, and use a
grand-canonical ensemble with zero chemical potential and field at
$T/D=10^{-7}$. The spin-degenerate level is at zero energy:

```math
H=\sum_{k\sigma}\epsilon_k c^\dagger_{k\sigma}c_{k\sigma}
 +\sum_{k\sigma}(V_k c^\dagger_{k\sigma}d_\sigma+\mathrm{H.c.}),\qquad
\pi\sum_k |V_k|^2\delta(\omega-\epsilon_k)=\Gamma\,\Theta(D-|\omega|).
```

Here $\sigma=\uparrow,\downarrow$ and $\Gamma/D=0.01$ **per spin**.
For $\mathop{\mathrm{Im}}z\gt 0$ the hybridization and Green function are

$$
\Delta(z)=\frac{\Gamma}{\pi}\log\frac{z+D}{z-D},\qquad
G(z)=\frac{1}{z-\Delta(z)}.
$$

Use the principal logarithm: $\mathop{\mathrm{Im}}\Delta^R=-\Gamma$ inside
the band. The continuum part of $A=-\mathop{\mathrm{Im}}G^R/\pi$ is

$$
A_c(x)=\frac{\Gamma/\pi}
 {[x-(2\Gamma/\pi)\mathop{\mathrm{atanh}}(x/D)]^2+\Gamma^2},
\qquad |x|\lt D.
$$

At the Fermi level $\pi\Gamma A_c(0)=1$. The hard edges also give poles
at $\pm(D+\delta)$, each with residue $Z_b$. Writing $D=1$,

$$
\delta=(2+\delta)e^{-\pi(1+\delta)/\Gamma},\qquad
Z_b=\left[1+\frac{2\Gamma}{\pi\delta(2+\delta)}\right]^{-1}.
$$

The [calculation](../../packe/flat.py) iterates this equation for the
**offset**, since even at 80 decimal digits the pole energy rounds to the
edge. `poles/offset` is $7.30120616\times10^{-137}D$ and `poles/residue`
is $2.29374156\times10^{-134}$. The [tests](../../tests/test_spectra.py)
resolve the actual pole at 180 digits and check the per-spin zeroth and
second moments, $1$ and $2D\Gamma/\pi$.

## Local spin spectrum

Set $S_z=(n_{d\uparrow}-n_{d\downarrow})/2$. Our retarded correlator is
$C^R(t)=-i\Theta(t)\langle[S_z(t),S_z(0)]\rangle$, transformed with
$e^{i\omega t}$. We give the positive-frequency **commutator density**
$B=-\mathop{\mathrm{Im}}C^R/\pi$, with no Bose factor. With
$f(x)=1/(e^{x/T}+1)$, Wick contraction gives

```math
B(\omega)=\frac12\int dx\, A(x)A(x+\omega)[f(x)-f(x+\omega)].
```

Both spins contribute, each with coefficient $1/4$. For the continuum,
particle-hole symmetry gives the numerically convenient expression

```math
\begin{aligned}
B_c(\omega)={}&\int_0^{\omega/2} A_c(x)A_c(\omega-x)\,dx
\\ &+T\int_0^\infty \frac{A_c(Ty)[A_c(\omega+Ty)-A_c(\omega-Ty)]}{1+e^y}\,dy ,
\end{aligned}
```

where $A_c$ vanishes outside the band. Cutting the second integral at
$y=100$ omits at most $Te^{-100}/(\pi\Gamma)^2\lt 4\times10^{-48}/D$.
On the grid $\omega\le0.2D$, transitions between a pole and the band
involve two energies of the same sign, both of magnitude at least $0.8D$;
their total contribution is at most $Z_b e^{-0.8D/T}/(\pi\Gamma)$.
The inter-pole line is outside the grid. At $T,\omega\ll\Gamma$,
$B(\omega)/\omega\to A_c(0)^2/2$ in the joint low-energy limit.

## Results and precision

There are 21 strictly positive frequencies in `spectral/omega`.
`spectral/G_ret` and `spectral/A` refer to the real rim. `resolved/G`
is the **different** observable $G(\omega+i\eta)$ at
`resolved/eta` $=0.3\omega$, so a solver can compare at a precisely specified
Lorentzian resolution. `spin/B` is the real-axis spin density.

| $\omega/D$ | $D A$ | $D B$ | $D G(\omega+0.3i\omega)$ |
|---:|---:|---:|---:|
| $10^{-6}$ | 31.830988 | 0.000506606 | $0.009936-99.99702i$ |
| $10^{-3}$ | 31.519791 | 0.503293 | $9.28300-96.20969i$ |
| 0.01 | 16.017141 | 3.012481 | $37.18208-48.57493i$ |
| 0.05 | 1.239407 | 0.720091 | $16.08610-8.06362i$ |
| 0.2 | 0.080411 | 0.046567 | $4.48242-1.57004i$ |

All eight datasets agree at 40 and 80 decimal digits to better than
$10^{-30}$ before rounding (relative for both pole quantities), and round
identically to binary64. Each absolute error estimate is one ulp at the
largest magnitude plus the precision threshold. This gives
$3.56\times10^{-15}$ for $DA$ and $4.45\times10^{-16}$ for $DB$, rounded
up. Independent binary64 quadrature integrates the bare bath on dyadic
panels and the original Fermi difference on panels resolving $T$ and
$\Gamma$. It agrees within $1.26\times10^{-13}$ for $DG$ at finite
resolution and $4.45\times10^{-16}$ for $DB$.

## NRG Ljubljana calibration

The [24 native calculations](../../packe/spectra.py) use the
[same FDM protocol](../siam-003/#native-calculation) as the interacting
problem, with QR diagonalization for the degenerate free spectrum.
There are three series of eight twists. On the primary mesh, an independent
one-particle diagonalization of each actual Wilson chain gives energies
$e_i$ and impurity weights $p_i$. For positive frequencies the spin lines
at $e_j-e_i\gt 0$ have areas $p_i p_j[f(e_i)-f(e_j)]/2$. Apply the same
log-Gaussian kernel to these lines and to the one-particle spectrum; for
the finite-resolution column use the Cauchy transform directly.

| Maximum absolute difference | $DA$ | $DB$ | $D G(\omega+i\eta)$ |
|---|---:|---:|---:|
| Untruncated chain vs continuum | 0.223 | 0.0380 | 0.000468 |
| Native FDM vs untruncated chain | 1.202 | 0.0448 | 2.994 |
| Native FDM vs continuum | 1.424 | 0.0738 | 2.994 |

The first row includes discretization, finite chain length and, for $A,B$,
broadening. The second isolates the additional many-body approximations and
binning. Each maximum is taken separately after averaging over twists.
At $\omega=10T$ the relative error in $B$ is 56.4%; at $20T$ it is 5.46%.
For $\omega\ge50T$ it stays below 4.47%. The largest relative error in
$A$ is 15.1% at $\omega/D=0.06$, on the tail of the resonance.

The [unscaled sensitivity estimate](../siam-003/#uncertainty) misses the
error in $A$ at $\omega/D=0.01,0.02,0.03$ and in $B$ at $0.01,0.02$.
The largest ratios of error to estimate are 1.35 and 1.40. A factor of
two covers all points in this calibration. The finite-resolution $G$
needs no such factor here. The [report](validation.json) gives all errors
and estimates by frequency. These empirical NRG estimates are distinct
from the precision of the continuum reference.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify rlm-001
python -m packe generate rlm-001 --output runs/rlm-001.h5
python -m packe verify rlm-001 --reference runs/rlm-001.h5
```

For the calibration, follow the [pinned build instructions](../siam-003/#reproduction), then:

```sh
python -m packe verify rlm-001 --nrg --jobs 4 --report runs/rlm-check.json
```

To reanalyze a completed sweep add `--from-runs` with its printed directory
and choose a new report name. The input digest convention is the same as
for `siam-003`.

## Comparing another solver

Supply `omega A`, `omega A B` or `omega eta ReG ImG` in the units of
the table, in increasing order on the complete grid. Both frequency and
resolution are checked to relative tolerance $10^{-13}$.

```sh
python -m packe compare rlm-001 spectra.dat --atol 1e-10
python -m packe compare rlm-001 resolved.dat --atol 1e-10
```
