# ssh-001 · A resonant level at the end of a dimerized chain

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

The two baths have identical bulk bands. A chain beginning with a weak
bond has a zero-energy end state; a chain beginning with a strong bond
does not. Attaching the same resonant level removes the zero mode in the
first case and creates one in the second. The impurity entropy therefore
tends to $-\ln 4$ or $+\ln 4$, respectively.

The negative sign is a property of the **difference** between two systems.
The same distinction matters for spin response. At $T/D=0.05$ the weak-first
chain has $T\chi_{\rm imp}=-0.115865089074$ for a uniform field but
$T\chi_{\rm loc}=0.027997696187$ for a field on the impurity alone.

## Physical problem

Consider a spin-degenerate level $d$ coupled to site 1 of a semi-infinite
[Su–Schrieffer–Heeger chain](https://doi.org/10.1103/PhysRevLett.42.1698).
At chemical potential zero the Hamiltonian is

$$
\begin{aligned}
H_{\rm host}&=\sum_{j=1}^\infty\sum_\sigma
 t_j(c^\dagger_{j\sigma}c_{j+1,\sigma}+\mathrm{H.c.}),\\
H_{\rm full}&=H_{\rm host}+V\sum_\sigma(d^\dagger_\sigma c_{1\sigma}+\mathrm{H.c.}),
\qquad t_{2j-1}=a,\quad t_{2j}=b .
\end{aligned}
$$

Here $\sigma=\uparrow,\downarrow$. All onsite energies, interactions and
fields vanish. Use the grand-canonical ensemble with $k_B=\hbar=g_{\rm e}\mu_B=1$.
Set $D=a+b=1$ and express all energies, temperatures and frequencies in
units of $D$. Take $V=1/4$ at both ends.

| End index | First bond $a$ | Second bond $b$ | Zero mode in host | Zero mode in full system |
|---|---:|---:|---|---|
| 0, weak first | 1/4 | 3/4 | Yes | No |
| 1, strong first | 3/4 | 1/4 | No | Yes |

Both bands have dispersion $\pm\sqrt{a^2+b^2-2ab\cos k}$, where $k$ is
measured from the gap minimum. They occupy $[-1,-g]$ and $[g,1]$ with
$g=|a-b|=1/2$. For the host, a zero-energy solution on odd sites has
$\psi_{2j+1}=(-a/b)^j\psi_1$ and $\psi_{2j}=0$. It is normalizable
only for $a\lt b$; then the weight on site 1 is $Z_{\rm end}=1-a^2/b^2=8/9$.
See [Asbóth, Oroszlány and Pályi, Chap. 1](https://arxiv.org/abs/1509.02295)
for the boundary-state construction.

## Surface resolvent and impurity spectrum

Let $s_{ab}(z)$ be the host Green function at site 1 per spin. Removing
that site switches the termination. The two continued fractions obey
$s_{ab}=1/(z-a^2s_{ba})$ and $s_{ba}=1/(z-b^2s_{ab})$. The solution
with $s_{ab}(z)\sim1/z$ gives

$$
\begin{aligned}
s_{ab}(z)&=\frac{z^2+b^2-a^2-R(z)}{2b^2z},\qquad
R(z)^2=(z^2-1)(z^2-g^2),\\
\Delta(z)&=V^2s_{ab}(z),\qquad F(z)=z-\Delta(z),\qquad G(z)=1/F(z).
\end{aligned}
$$

Choose $R(z)\sim z^2$ at infinity. It is negative on the imaginary axis
and in the gap. On the upper rim of the positive band it equals
$i\sqrt{(1-x^2)(x^2-g^2)}$. The continuous hybridization and local spectrum
are $`\Gamma(x)=-\mathrm{Im}\,\Delta(x+i0)`$ and
$`A(x)=-\mathrm{Im}\,G(x+i0)/\pi`$, both even. For the weak-first host,
the **full** hybridization also contains $\pi V^2 Z_{\rm end}\delta(x)$.
Omitting that term would change the low-energy physics.

The impurity poles solve $F(E)=0$ and have local weights $Z=1/F'(E)$.
For the weak-first host the impurity and end orbital form an in-gap pair:

$$
E=\pm E_b,\qquad
E_b^2=V^2\left(1-\frac{a^2}{b^2-V^2}\right),\qquad
Z_b=\frac{V^2}{2E_b^2}\left[1-\frac{a^2b^2}{(b^2-V^2)^2}\right].
$$

For the strong-first host, adding the dot with $V=1/4$ simply extends
the alternating chain by one site. Its local $G$ is exactly the weak-first
surface resolvent. There are no exterior poles for these hoppings.

| End | Impurity poles | Weight per pole | Total continuous weight per spin |
|---|---:|---:|---:|
| Weak first | $\pm\sqrt{14}/16$ | $55/112$ | $1/56$ |
| Strong first | $0$ | $8/9$ | $1/9$ |

For example, at $\beta D=20$ the first positive Matsubara values are:

| End | $\Delta(i\pi/\beta)/D$ | $D G(i\pi/\beta)$ |
|---|---:|---:|
| Weak first | $-0.355745197031276i$ | $-1.949983585162994i$ |
| Strong first | $-0.018607911443573i$ | $-5.691923152500409i$ |

## Impurity thermodynamics

Take the thermodynamic limit before $T\to0$. Subtract the host with
the **same** termination and with the impurity orbital removed:

$$
S_{\rm imp}=S_{\rm full}-S_{\rm host},\qquad
T\chi_{\rm imp}=\langle S_{z,\rm tot}^2\rangle_{\rm full}
                -\langle S_{z,\rm host}^2\rangle_{\rm host}.
$$

The field couples uniformly to all spins. The mean spin vanishes and
total $S_z$ is conserved. Each spin-degenerate zero orbital contributes
$\ln4$ and $1/8$ to the corresponding system, independently of its
probability on any one site.

For one spin, let $N(x)$ count the excess number of states in $[-x,x]$.
The ratio of full and host one-particle characteristic determinants is
$F(z)$, so the excess density is $`-\mathrm{Im}\,\partial_x\ln F(x+i0)/\pi`$.
Particle-hole symmetry gives $N(x)=1-2\arg F(x+i0)/\pi$ for $x\gt 0$.
In the weak-first gap it is $-1$ below $E_b$ and $+1$ above it.
In the strong-first gap it is $+1$ throughout.

Put $f(x)=1/(1+e^{x/T})$. For entropy and spin variance, respectively,
the contribution of one spin-degenerate orbital is

$$
s(x)=2[\ln(1+e^{-x/T})+(x/T)f(x)],\qquad
c(x)=\tfrac12 f(x)[1-f(x)] .
$$

Integrating the count by parts gives either observable with $\phi=s$ or $c$:

```math
X_{\rm imp}=\begin{cases}
2\phi(E_b)-\phi(0),&\text{weak first},
\\ \phi(0),&\text{strong first}
\end{cases}
\quad+\int_g^1 [1-N(x)]\phi'(x)\,dx .
```

The table gives selected temperatures. For the weak-first bath the uniform
spin contribution has already changed sign at $T/D=0.125$, while the
impurity entropy is still positive.

| End | $T/D$ | $S_{\rm imp}$ | $T\chi_{\rm imp}$ | $T\chi_{\rm loc}$ |
|---|---:|---:|---:|---:|
| Weak first | 1 | 1.355724107303 | 0.121204844219 | 0.123717534984 |
| Weak first | 0.125 | 0.180971683615 | −0.009573844630 | 0.076504526295 |
| Weak first | 0.05 | −1.176765448388 | −0.115865089074 | 0.027997696187 |
| Weak first | 0.01 | −1.386294354311 | −0.124999999930 | 0.005253014563 |
| Strong first | 1 | 1.359223790203 | 0.121771280437 | 0.123777672677 |
| Strong first | 0.125 | 1.357519321343 | 0.123606621844 | 0.107554454763 |
| Strong first | 0.05 | 1.386164363493 | 0.124997137634 | 0.102311032774 |
| Strong first | 0.01 | 1.386294361120 | 0.125000000000 | 0.099474557124 |

## Local spin response

For a field coupling to $S_d^z=(n_{d\uparrow}-n_{d\downarrow})/2$, define

```math
\chi_{\rm loc}(i\nu_m)=\int_0^\beta d\tau\,e^{i\nu_m\tau}
 \langle S_d^z(\tau)S_d^z(0)\rangle,\qquad \nu_m=2\pi m/\beta .
```

The thermodynamic column uses $T\chi_{\rm loc}(0)$ at each temperature.
There is no host subtraction for this local probe. The equal-time moment
$\langle(S_d^z)^2\rangle=1/8$ is temperature independent, but $S_d^z$ is
not conserved.

Write the local spectral measure per spin as
$`d\mu(x)=A(x)\,dx+\sum_p Z_p\delta(x-E_p)\,dx`$. Wick contraction gives

```math
\chi_{\rm loc}(i\nu_m)=\frac12\iint d\mu(x)d\mu(y)
\frac{[f(x)-f(y)]\,(y-x)}{(y-x)^2+\nu_m^2}.
```

At $m=0$ the equal-energy quotient is $-f'(x)$. Discrete poles thus
give an extra **static** contribution

$$
\chi_{\rm el}=\frac{\beta}{8}\sum_p
 \frac{Z_p^2}{\cosh^2(\beta E_p/2)} .
$$

It is absent at every nonzero frequency. The other terms reduce by symmetry to

```math
\chi_{\rm loc}(i\nu_m)-\delta_{m0}\chi_{\rm el}
 =\int_{0^+}^\infty d\mu(x)\,\tanh(\beta x/2)\,\mathrm{Re}\,G(x+i\nu_m).
```

At zero frequency use the principal value on the band and remove the
self-pole $Z_b/(z-E_b)$ before evaluating the real part at $E_b$.
The zero orbital has no separate term in this last integral. At the
strong-first end its elastic response gives $T\chi_{\rm loc}\to(8/9)^2/8=8/81$,
whereas $T\chi_{\rm imp}\to1/8$. The weak-first end has finite
$\chi_{\rm loc}(0)$ as $T\to0$, hence $T\chi_{\rm loc}\to0$.

| End, $\beta D=20$ | $D\chi_{\rm loc}(0)$ | $D\chi_{\rm el}$ | $D\chi_{\rm loc}(i\nu_1)$ |
|---|---:|---:|---:|
| Weak first | 0.559953923743 | 0.044060252356 | 0.357416487542 |
| Strong first | 2.046220655477 | 1.975308641975 | 0.059095112727 |

## Reading the data

The leading axis is the termination index (0 weak first, 1 strong first)
except for shared grids and the three individually labelled pole rows.
The Matsubara grids store real $\omega_n$ and $\nu_m$; the arguments of
the functions are $i\omega_n$ and $i\nu_m$. Both grids use $\beta D=20$.

| HDF5 path | Shape | Contents |
|---|---:|---|
| `bath/first`, `bath/edge_weight` | 2 | First host hopping and zero-mode weight at site 1 |
| `thermo/T` | 12 | Decreasing $T/D$ |
| `thermo/S_imp`, `thermo/Tchi_imp`, `thermo/Tchi_loc` | 2 × 12 | Entropy difference, uniform spin variance difference, local response times $T$ |
| `limits/S_imp`, `limits/Tchi_imp`, `limits/Tchi_loc` | 2 | Exact low-temperature limits |
| `poles/termination`, `poles/omega`, `poles/weight` | 3 | End index, signed energy and integrated impurity weight per spin |
| `spectral/omega` | 15 | Positive in-band energies $x$ |
| `spectral/Gamma`, `spectral/G_ret`, `spectral/A`, `spectral/excess` | 2 × 15 | $\Gamma/D$, $D G^R$, $D A$, $N(x)$ |
| `green/index`, `green/omega` | 100 | $n=-50,\ldots,49$ and $\omega_n/D=(2n+1)\pi/(\beta D)$ |
| `green/Delta`, `green/up`, `green/down` | 2 × 100 | $\Delta(i\omega_n)/D$ and $D G_\sigma(i\omega_n)$ |
| `spin/index`, `spin/omega` | 50 | $m=0,\ldots,49$ and $\nu_m/D$ |
| `spin/chi`, `spin/elastic` | 2 × 50, 2 | $D\chi_{\rm loc}(i\nu_m)$ including the static contribution, and $D\chi_{\rm el}$ alone |

## Numerical accuracy

The [calculation](../../packe/ssh.py) changes variables to crystal momentum
$k\in[0,\pi]$, with $dx/dk=ab\sin k/x$. The trapezoidal rule uses 120
and 240 intervals at 40 and 80 decimal digits, respectively. Both endpoints
give zero. The full local spectrum including poles must have zeroth and
second moments $1$ and $V^2$ within $10^{-30}$.

All 26 datasets must agree within $10^{-30}$ before rounding and give
identical binary64 components. The maximum change was $3.49\times10^{-40}$.
The `estimated_abs_error` attribute gives one binary64 spacing at the
largest absolute value plus $10^{-30}$, or zero for integer labels.
Examples are $2.22\times10^{-16}$ for $S_{\rm imp}$, $8.88\times10^{-16}$
for $D G(i\omega_n)$ and $4.44\times10^{-16}$ for $D\chi_{\rm loc}$.
These are numerical estimates, not rigorous quadrature bounds.

**Independent checks.** Diagonalizing open hosts of 97 and 98 sites and the
corresponding full systems gives maximum differences $6.88\times10^{-15}$
in entropy and $2.22\times10^{-15}$ in $D\chi_{\rm loc}$. The far end
always terminates on a strong bond to avoid a second boundary mode.
All states enter the finite-chain Kubo sum. For comparison with the
continuum elastic term, retain only the diagonal contributions from gap
poles: each extended state has local weight of order the inverse chain
length, so the sum of their squared weights vanishes in the limit.

The [tests](../../tests/test_ssh.py) also sum the Matsubara bubble
$-\sum_n G(i\omega_n)G(i\omega_n+i\nu_m)/(2\beta)$ directly. Subtracting
the bubble of the isolated dot–site-1 dimer before summation makes the
remaining summand decay as $\omega_n^{-6}$. The dimer contribution is
added back analytically, including its elastic term.

## NRG Ljubljana

The [native checks](../../packe/nrg.py) use the
[manual chain interface](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/docs/docs/nrginit-workflow.md#manual-scalar-chains)
with the physical alternating hoppings. The host and full runs use
identical bath lengths $L$ and temperatures. There is no logarithmic
discretization of the bath and no state truncation. With `QS` symmetry,
`calc0=true`, $\Lambda=2$ and $z=1$, choose
$`\bar\beta=\beta D\,2^{1-L/2}/(2\ln2)`$ so the last shell has $T/D=0.05$.

The verifier checks all 36 shell traces against one-particle diagonalization
and all 18 local `CHIT` values against the static Kubo sum. An odd site
count gives two singlets and a spin doublet at the ground energy; an even
count gives one singlet. The largest observed splitting within the ground
multiplets was $1.25\times10^{-14}D$. The solver uses `fixeps=1e-12` in
shell units to group numerically split levels. The smallest nonzero
many-body spacing of these finite systems exceeds $0.003D$.

The full-density-matrix calculation evaluates the per-spin Green function
and the spin-triplet correlator at 50 Matsubara frequencies each.
`sigma_d` gives one spin component; the native bosonic Green function is
$-\chi_{\rm loc}$. For the elastic term multiply the zero-frequency weight
of the **greater** spin spectrum by $\beta$, including all diagonal terms
of the finite chain. The total greater weight must be $1/8$.

The unbroadened fermionic lines are split between neighbouring
[logarithmic bins](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/c%2B%2B/bins.hpp)
at 1000 bins per decade. For each nonzero line the interpolation preserves
the weighted mean of $\ln|\omega|$. Both innermost bins at
$\pm10^{-9}D$ are combined for a zero mode; its degeneracy is checked
independently in the level flow. The maximum deviation from a matched
finite chain across the checks was $2.29\times10^{-13}$, below the
absolute acceptance tolerance $10^{-12}$.

The table shows absolute deviations from the **semi-infinite** solution.
They measure the remaining finite-size effects.

| End | $L$ | $S_{\rm imp}$ | $T\chi_{\rm imp}$ | $T\chi_{\rm loc}$ | Max $D G$ error | Max $D\chi_{\rm loc}$ error |
|---|---:|---:|---:|---:|---:|---:|
| Weak first | 3 | $6.80\times10^{-3}$ | $3.56\times10^{-4}$ | $1.55\times10^{-4}$ | $1.46\times10^{-2}$ | $3.10\times10^{-3}$ |
| Weak first | 5 | $9.39\times10^{-4}$ | $4.97\times10^{-5}$ | $1.50\times10^{-5}$ | $1.47\times10^{-3}$ | $3.01\times10^{-4}$ |
| Strong first | 4 | $6.58\times10^{-5}$ | $1.62\times10^{-6}$ | $1.81\times10^{-4}$ | $6.19\times10^{-3}$ | $3.62\times10^{-3}$ |
| Strong first | 6 | $2.13\times10^{-5}$ | $5.87\times10^{-7}$ | $1.80\times10^{-5}$ | $6.24\times10^{-4}$ | $3.60\times10^{-4}$ |

In the [report](validation.json), `inputs_sha256` hashes the concatenated
hexadecimal SHA-256 digests of `param`, `theta.dat`, `xi.dat` and `zeta.dat`
in that order for each run. The order is weak before strong, shorter before
longer and `SIAM` before `CLEAN`.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify ssh-001
python -m packe generate ssh-001 --output runs/ssh-001.h5
python -m packe verify ssh-001 --reference runs/ssh-001.h5
```

For the eight native checks, follow the [pinned source and CMake instructions](../kondo-001/#reproduction)
through the configure step, then run:

```sh
cmake --build runs/build --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build/nrginit++:$PWD/runs/build/c++:$PATH"
python -m packe verify ssh-001 --nrg --report runs/ssh-check.json
```

Inputs, logs and outputs are preserved under `runs/ssh-001/nrg-*/`.

## Comparing another solver

Use one whitespace-separated table per comparison, in the units given
above. Give the weak-first block (`end=0`) followed by the strong-first
block (`end=1`). Within each block use all 12 decreasing temperatures,
15 increasing positive band energies, 100 increasing fermionic frequencies
or their 50 positive members, or 50 increasing nonnegative bosonic frequencies.
Include the full static response at zero. The separate pole table has
three rows: $-E_b,+E_b$ for end 0, then zero for end 1.

```text
# thermo.dat     end T S_imp Tchi_imp Tchi_loc
# spectrum.dat   end x Gamma A_per_spin
# poles.dat      energy weight_per_spin
# green.dat      end omega_n ReDelta ImDelta ReG ImG
# spin.dat       end nu_m chi_loc
```

```sh
python -m packe compare ssh-001 thermo.dat --atol 1e-10
python -m packe compare ssh-001 spectrum.dat --atol 1e-10
python -m packe compare ssh-001 poles.dat --atol 1e-10
python -m packe compare ssh-001 green.dat --atol 1e-10
python -m packe compare ssh-001 spin.dat --atol 1e-10
```

`--atol` applies to absolute observable differences, including pole energies
and masses. For complex quantities use the modulus of the difference.
The grid tolerance is $10^{-13}$, relative for temperature and absolute for frequency.
