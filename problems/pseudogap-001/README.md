# pseudogap-001 · A resonant level in a square-root pseudogap

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

The impurity entropy tends to $\ln 2$ although the Hamiltonian is quadratic.
A free spin would give the same entropy but $T\chi_{\rm imp}=1/4$. Here
$T\chi_{\rm imp}\to 1/16$. The distinction follows from the change in the
number of low-energy one-particle states when a resonant level is added to
the band. The exact continuum solution provides a test of Wilson-chain
thermodynamics down to $T/D=10^{-6}$.

## Physical problem

Set $k_B=\hbar=g_{\rm e}\mu_B=1$. The chemical potential, field, impurity
energy and interaction all vanish. The spin-degenerate level couples to
a single band:

$$
H=\sum_{k\sigma}\epsilon_k c^\dagger_{k\sigma}c_{k\sigma}
 +\sum_{k\sigma}(V_k c^\dagger_{k\sigma}d_\sigma+\mathrm{H.c.}),
\qquad \sigma=\uparrow,\downarrow .
$$

The per-spin hybridization has hard edges at the half-bandwidth $D=1$:

$$
\Gamma(\omega)=\pi\sum_k |V_k|^2\delta(\omega-\epsilon_k)
=\Gamma_0\left|\frac{\omega}{D}\right|^{1/2}\Theta(D-|\omega|),
\qquad \Gamma_0/D=0.5 .
$$

Use the grand-canonical ensemble. The host consists of the band alone,
with the impurity orbital removed. Define

$$
S_{\rm imp}=S_{\rm full}-S_{\rm host},\qquad
T\chi_{\rm imp}=\langle S_{z,\rm tot}^2\rangle_{\rm full}
                -\langle S_{z,\rm host}^2\rangle_{\rm host}.
$$

The probe field couples **uniformly** to all spins. The total spin projection
is conserved and its mean is zero. The thermodynamic limit precedes $T\to0$.

## Local spectrum

Write $x=\omega/D$, $g=\Gamma_0/D$ and use a dimensionless complex argument
$z$. The dimensionless hybridization and local Green function per spin are

```math
\begin{aligned}
\delta(z)&=\frac{\Delta(Dz)}{D}
=\frac{g}{\pi}\int_{-1}^1\frac{\sqrt{|t|}}{z-t}\,dt
\\ &=\frac{2g\sqrt z}{\pi}
\left[\mathop{\mathrm{atanh}}(1/\sqrt z)-\arctan(1/\sqrt z)\right],
\\ F(z)&=z-\delta(z),\qquad D G_\sigma(Dz)=1/F(z).
\end{aligned}
```

Use the principal branches off the real axis. On the upper rim of the
positive band, $0\lt x\lt 1$, put $y=\sqrt{x}$. Then

$$
F(x+i0)=gy[R(y)+i],\qquad
R(y)=1+\frac{y}{g}-\frac{2}{\pi}
\left[\mathop{\mathrm{atanh}}y+\arctan y\right].
$$

The in-band spectral density is

```math
D A_\sigma(Dx)=-D\,\mathrm{Im}\,G_\sigma^R(Dx)/\pi
=\frac{1}{\pi gy[1+R(y)^2]} .
```

It is even in energy and diverges as
$1/(2\pi g\sqrt{|x|})$ in these units. The singularity is integrable;
there is no local delta function at zero.

The hard edges give two additional poles at $\pm D x_b$, where
$F(x_b)=0$ and $x_b\gt 1$. Each pole carries local weight

$$
Z_b=\frac{1}{F'(x_b)}
=\left[\frac12+\frac{2g}{\pi(x_b^2-1)}\right]^{-1}.
$$

Here $x_b=1.001547675840241$ and $Z_b=0.009684733924883$.
The continuous part therefore has weight $0.980630532150235$ per spin.
At the first positive fermionic frequency for $\beta D=100$,
$\Delta(i\pi/\beta)/D=-0.105335359410142i$ and
$D G_\sigma(i\pi/\beta)=-7.312545495145003i$. Omitting the two poles from
the spectral integral changes the latter by about $6.06\times10^{-4}$.

## Counting states and computing the thermodynamics

Let $\Delta\rho(x)$ be the full minus host density of one-particle states
per spin per unit $x$. The ratio of the two one-particle characteristic
determinants is proportional to $F(z)$ by elimination of the band. Its
logarithmic derivative is the difference of the resolvent traces. Hence

```math
\begin{aligned}
\Delta\rho(x)&=-\frac{1}{\pi}\mathrm{Im}\,\partial_x\ln F(x+i0),
\\ N(x)&=\int_{-x}^{x}\Delta\rho(t)\,dt
=1-\frac{2}{\pi}\arg F(x+i0)
=\frac{2}{\pi}\arctan R(\sqrt{x}),\quad 0\lt x\lt 1 .
\end{aligned}
```

The phase lies between zero and $\pi$, and particle-hole symmetry fixes
the negative-energy phase. The jump at zero gives $N(0^+)=1/2$.
This half state per spin belongs to the **excess density**, which includes
the redistribution of band states. In particular, $N(x)$ can be negative
even where the local spectral density is positive.

| $x$ | $D A_\sigma(Dx)$ | $N(x)$ |
|---:|---:|---:|
| 0.000001 | 318.078635208549 | 0.500231250996 |
| 0.0001 | 31.600494185133 | 0.502304964476 |
| 0.01 | 2.960156956597 | 0.522312458232 |
| 0.1 | 0.801908790929 | 0.565178580340 |
| 0.6 | 0.259333388801 | 0.620272609102 |
| 0.99 | 0.476263464471 | 0.337461825535 |
| 0.999 | 0.624563641466 | −0.089025581039 |
| 0.9999 | 0.361267550542 | −0.456929087864 |

Between the band edge and the exterior pole, $N(x)=-1$. Crossing $x_b$
adds two whole states, one at each sign of energy, giving $N(x)=1$ above
the poles. The small local residues $Z_b$ do not enter this state count.

For $u=xD/T$ define $f(u)=1/(1+e^u)$. A spin-degenerate orbital contributes
the following entropy and spin variance:

$$
s(u)=2[\ln(1+e^{-u})+u f(u)],\qquad
c(u)=\tfrac12 f(u)[1-f(u)].
$$

Writing $t=T/D$, integration by parts gives either impurity contribution
with $\phi=s$ for entropy and $\phi=c$ for $T\chi$:

```math
X_{\rm imp}(t)=-\int_0^{1/t}N(tu)\,\phi'(u)\,du
                -\phi(1/t)+2\phi(x_b/t).
```

The last two terms integrate the piecewise constant count outside the band.
As $t\to0$ the integral tends to $\phi(0)/2$. This gives the resonant-level
limits $2r\ln 2$ and $r/8$ at $r=1/2$ in
[Fritz and Vojta, Eqs. (33)–(34)](https://doi.org/10.1103/PhysRevB.70.214427).
As $t\to\infty$ the free orbital contributes $\ln 4$ and $1/8$.

| $T/D$ | $S_{\rm imp}$ | $T\chi_{\rm imp}$ |
|---:|---:|---:|
| $10^{-0.5}$ | 0.9610962295585 | 0.0823996998459 |
| $10^{-1}$ | 0.8138786153347 | 0.0727304816088 |
| $10^{-2}$ | 0.7375434152446 | 0.0661934637114 |
| $10^{-3}$ | 0.7077559814714 | 0.0637113791012 |
| $10^{-4}$ | 0.6978256485880 | 0.0628875431983 |
| $10^{-5}$ | 0.6946325885843 | 0.0626230040095 |
| $10^{-6}$ | 0.6936175047531 | 0.0625389426511 |

## Reading the data

The temperature grid is $T_j/D=10^{-j/2}$ for $j=1,\ldots,12$. The
one-particle resolvent is temperature independent. The separate choice
$\beta D=100$ fixes only the Matsubara grid $\omega_n=(2n+1)\pi/\beta$.

| HDF5 path | Shape | Contents |
|---|---:|---|
| `thermo/T`, `thermo/S_imp`, `thermo/Tchi_imp` | 12 | $T/D$, entropy and uniform spin variance differences |
| `limits/S_imp`, `limits/Tchi_imp` | scalar | Exact $T\to0$ limits |
| `green/index`, `green/omega` | 100 | $n=-50,\ldots,49$ and $\omega_n/D$ |
| `green/Delta` | 100 | $\Delta(i\omega_n)/D$ |
| `green/up`, `green/down` | 100 | $D G_\sigma(i\omega_n)$ |
| `spectral/omega`, `spectral/G_ret` | 18 | Positive in-band $x$ and $D G_\sigma^R(Dx)$ |
| `spectral/A`, `spectral/excess` | 18 | $D A_\sigma(Dx)$ and $N(x)$ |
| `poles/omega`, `poles/weight` | 2 | Exterior pole positions in units of $D$ and integrated local weights per spin |

## Numerical accuracy

The [calculation](../../packe/pseudogap.py) solves for the pole in
$\ln[(\sqrt{x_b}+1)/(\sqrt{x_b}-1)]$ and integrates the thermal functions
by tanh–sinh quadrature. Cutting the in-band integral at $u=220$ when
$1/t\gt 220$ discards at most $442e^{-220}\lt 1.27\times10^{-93}$ in either
observable. Substitution $x=y^2$ removes the local spectral singularity
in the checks of the zeroth and second moments. Including the two poles,
the moments in units of $D$ are $1$ and $4g/(3\pi)$.

All 16 datasets were evaluated at 40 and 80 decimal digits. The maximum
change before rounding was below $1.51\times10^{-38}$. Verification requires
agreement to $10^{-30}$ and identical binary64 components. Each dataset
records `unit`, `precision_change` and `estimated_abs_error`: one binary64
spacing at the largest magnitude plus $10^{-30}$, or zero for integer indices.
The estimates are $1.11\times10^{-16}$ for $S_{\rm imp}$,
$1.39\times10^{-17}$ for $T\chi_{\rm imp}$ and $8.88\times10^{-16}$ for
$D G_\sigma(i\omega_n)$. These are numerical estimates, not rigorous bounds
on the quadrature error.

**Independent bath quadrature.** Use 16 Gauss–Legendre nodes on each of
22 panels in $y=\sqrt{x}$, with boundaries at $0$, $2^{-11},\ldots,2^{-1}$
and their reflections about $1/2$. Each node with weight $w_i$ gives two
levels $\pm e_i=\pm y_i^2$ and squared coupling $v_i^2=2g e_i w_i/\pi$
to each. The 704-level star plus the impurity has one zero mode and paired
energies given by the interlacing positive roots of

$$
1=\sum_i\frac{2v_i^2}{x^2-e_i^2}.
$$

Subtracting the original bath modes gives maximum errors of
$8.44\times10^{-15}$ in entropy and $4.58\times10^{-16}$ in spin variance.
The star resolvent agrees within $8.89\times10^{-16}$ in $D G$.
The finite star alone would give a free orbital as $T\to0$; it checks
the **finite** temperatures only. The [tests](../../tests/test_pseudogap.py)
also evaluate the principal-value hybridization directly, reconstruct the
first Matsubara value from the local spectrum and check both thermal limits.

## NRG Ljubljana

The [native checks](../../packe/continuum.py) use charge U(1) and spin SU(2)
symmetry (`QS`), `dsyev` for both highly degenerate spectra, and the
[manual chain interface](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/docs/docs/nrginit-workflow.md#manual-scalar-chains).
For twists $z=i/8$, $i=1,\ldots,8$, put $p=1+r=3/2$, $\epsilon_0=1$ and
$\epsilon_j=\Lambda^{1-j-z}$ for $j\ge1$. On the positive half-band
the normalized weights and representative energies are

$$
w_j=\epsilon_j^p-\epsilon_{j+1}^p,\qquad
\mathcal E_j^p=(1-z)\delta_{j0}+\frac{w_j}{p\ln\Lambda},\qquad j\ge0.
$$

These solve the [Z-discretization equation](https://doi.org/10.1016/j.cpc.2009.02.007)
on a fixed logarithmic mesh: $-\partial_z\mathcal E_j^p=w_j$.
Keep $j=0,\ldots,80$, normalize the retained weights, reflect the star
about zero and [tridiagonalize](../../packe/thermo.py) at 200 decimal digits.
All onsite energies vanish. The impurity couples to
$f_0$ with amplitude $D\sqrt{4g/(3\pi)}$. The `SIAM` and `CLEAN` runs use
identical chains and shell temperatures. For $\Lambda=10^{1/k}$ the selected
shell is $kj+b$ at temperature index $j$, using the
[matched-shell prescription](../siam-002/#numerical-procedure) with target
$\bar\beta=1.2$. The eight differences are averaged without interpolation.

| Mesh | $k$ | $\Lambda$ | Multiplet target | Last site | Max error in $S_{\rm imp}$ | Max error in $T\chi_{\rm imp}$ |
|---|---:|---:|---:|---:|---:|---:|
| Coarse | 2 | 3.16228 | 600 | 26 | $1.19\times10^{-3}$ | $1.89\times10^{-4}$ |
| Fine | 3 | 2.15443 | 1200 | 37 | $9.65\times10^{-5}$ | $2.45\times10^{-5}$ |

The table compares NRG with the continuum. A separate check diagonalizes
each quadratic chain without many-body truncation, including its exact zero
mode for odd length. It checks all 1040 shell traces before subtraction.
On the fine mesh the largest shifts in the twist averages due to truncation
are $1.34\times10^{-5}$ and $4.29\times10^{-7}$, respectively.

At $T/D=10^{-6}$ the coarse mesh gives $S_{\rm imp}=0.693133786$, slightly
**below** $\ln 2$, even though the continuum value is $0.693617505$.
Removing many-body truncation changes the coarse value by only
$3.20\times10^{-11}$. The undershoot arises from the discretized finite
chains. The finer mesh gives $0.693521037$ at the same temperature.

The [report](validation.json) records the NRG and untruncated curves,
acceptance tolerances and deviations. `inputs_sha256` hashes the concatenated
hexadecimal SHA-256 digests of `param`, `theta.dat`, `xi.dat` and `zeta.dat`
in that order for each run, coarse before fine, increasing twist and `SIAM`
before `CLEAN`. The NRG comparison is independent of the reference generation.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify pseudogap-001
python -m packe generate pseudogap-001 --output runs/pseudogap-001.h5
python -m packe verify pseudogap-001 --reference runs/pseudogap-001.h5
```

For the 32 native runs, follow the [pinned source and CMake instructions](../kondo-001/#reproduction)
through the configure step, then run:

```sh
cmake --build runs/build --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build/nrginit++:$PWD/runs/build/c++:$PATH"
python -m packe verify pseudogap-001 --nrg --jobs 4 --report runs/pseudogap-001-check.json
```

Inputs, logs and outputs are kept under `runs/pseudogap-001/nrg-*/`.

## Comparing another solver

Supply one whitespace-separated table per comparison. Use all 12
temperatures in decreasing order, all 18 positive in-band energies in
increasing order, or all 100 fermionic frequencies or the 50 positive ones
in increasing order. The spectral table contains the continuous part only.

```text
# thermo.dat
# T/D    S_imp    Tchi_imp

# spectrum.dat
# omega/D    D*A_per_spin

# green.dat
# omega_n/D    D*ReG_up  D*ImG_up  D*ReG_down  D*ImG_down
```

```sh
python -m packe compare pseudogap-001 thermo.dat --atol 1e-4
python -m packe compare pseudogap-001 spectrum.dat --atol 1e-10
python -m packe compare pseudogap-001 green.dat --atol 1e-10
```

The grid tolerance is $10^{-13}$, relative for temperature and absolute
for frequency. The default solver tolerance of $10^{-12}$ applies to
absolute differences, using the complex modulus for $G$.
