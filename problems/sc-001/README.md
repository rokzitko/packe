# sc-001 · A Josephson junction in the superconducting atomic limit

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

A single interacting level couples to two superconductors. Increasing their
phase difference weakens the induced pairing until the ground state changes
from an even spin singlet to an odd spin doublet. The parameters place the
crossing exactly at $\phi=\pi/2$. Here a normal spectral line survives at
zero energy even though its anomalous weight vanishes.

## Physical problem

Take the wide-band limit at fixed normal-state widths
$\Gamma_\alpha=\pi\rho_\alpha |V_\alpha|^2$ for $\alpha=L,R$, then take
both superconducting gaps to infinity. Here $\rho_\alpha$ is the normal
density of states per spin and $V_\alpha$ the tunnelling amplitude.
Only a static pairing term remains. There is no normal lead or magnetic field.
The [order of limits](https://doi.org/10.1103/PhysRevB.79.224521) matters:
at fixed bandwidth an infinite gap would eliminate the induced pairing.

Write $n_\sigma=d^\dagger_\sigma d_\sigma$, $n_d=n_\uparrow+n_\downarrow$
and $P=d_\downarrow d_\uparrow$. Energies are relative to the chemical
potential, with the empty-dot diagonal matrix element set to zero.
The grand-canonical generator is

$$
K=\epsilon_d n_d+U n_\uparrow n_\downarrow
  -\eta P^\dagger-\eta^* P,\qquad
\eta=\Gamma_L+\Gamma_R e^{i\phi}.
$$

The left phase is zero and $\phi$ is the right phase minus the left.
The minus sign in $K$ fixes the gauge for all anomalous quantities.
In [Oguri, Tanaka and Bauer, Eqs. (4)–(6)](https://doi.org/10.1103/PhysRevB.87.075432),
set $\Gamma_N=0$, take $\Delta_d=-\eta$ and add $\epsilon_d$ to their
Hamiltonian to match the energy zero.

In units of $E_\ast$ the exact parameters are

$$
\epsilon_d=-0.2,\quad U=1,\quad \Gamma_L=0.32,\quad
\Gamma_R=0.24,\quad \beta=20,\quad \phi_j=j\pi/6,\quad j=0,\ldots,6 .
$$

Set $k_B=1$. The inverse temperature is in units of $E_\ast^{-1}$.
The trace runs over all four dot states, with no restriction on fermion
parity. The thermodynamics refer to $K$ alone, with the bulk leads removed.
For $`Z=\mathrm{Tr}\,e^{-\beta K}`$ the stored quantities are $E=\langle K\rangle$,
$F=-\ln Z/\beta$, $S=\beta(E-F)$ and $C=\beta^2(\langle K^2\rangle-E^2)$.

## Crossing and current

Put $\xi=\epsilon_d+U/2$ and $R=\sqrt{\xi^2+|\eta|^2}$. In the even basis
$(|0\rangle,P^\dagger|0\rangle)$ the matrix and its eigenvalues are

```math
K_{\mathrm{even}}=\begin{pmatrix}0&-\eta^*\\-\eta&2\xi\end{pmatrix},
\qquad E_\pm=\xi\pm R.
```

Both members of the odd doublet have energy $E_D=\epsilon_d$. The signed
splitting $g=E_D-E_-=R-U/2$ is positive on the singlet side. Here
$R^2=0.25+0.1536\cos\phi$ in squared energy units. The ground state at
$\pi/2$ is threefold degenerate, with energies $(-0.2,-0.2,-0.2,0.8)$
for the four states.

Let $p_a=e^{-\beta E_a}/Z$ be the probability of **one** eigenstate, so
$p_-+2p_D+p_+=1$. The pair amplitude and equilibrium Josephson current are

$$
\begin{aligned}
\langle P\rangle &= \frac{\eta}{2R}(p_--p_+),\\
I &= \frac{2e}{\hbar}\frac{\partial F}{\partial\phi}
   =\frac{2e}{\hbar}\frac{\Gamma_L\Gamma_R\sin\phi}{R}(p_--p_+).
\end{aligned}
$$

Here $e\gt 0$ is the elementary charge. With $I_\ast=eE_\ast/\hbar$ the
finite-temperature results are:

| $\phi$ | $g/E_\ast$ | $\mathrm{Re}\langle P\rangle$ | $\mathrm{Im}\langle P\rangle$ | $I/I_\ast$ |
|---:|---:|---:|---:|---:|
| $0$ | 0.135295207 | 0.388789956 | 0.000000000 | 0.000000000 |
| $\pi/6$ | 0.118887310 | 0.359713960 | 0.081777009 | 0.104674572 |
| $\pi/3$ | 0.071664237 | 0.260547532 | 0.123076790 | 0.157538291 |
| $\pi/2$ | 0.000000000 | 0.106666666 | 0.080000000 | 0.102400000 |
| $2\pi/3$ | -0.083826959 | 0.020547621 | 0.021353714 | 0.027332754 |
| $5\pi/6$ | -0.157978805 | 0.003407174 | 0.003645534 | 0.004666284 |
| $\pi$ | -0.189516506 | 0.001438775 | 0.000000000 | 0.000000000 |

The current for $\pi/2\lt\phi\lt\pi$ comes from thermally occupied singlets.
In this infinite-gap model the doublet alone carries no current. At zero
temperature the one-sided limits at the crossing are $0.3072 I_\ast$ and
zero. Taking $T\to0$ at the crossing gives the equal mixture of the three
ground states, hence $0.1024 I_\ast$ and entropy $\ln 3$.

## Nambu spectrum

For $\Psi=(d_\uparrow,d^\dagger_\downarrow)^T$ define
$G_{ab}(\tau)=-\langle T_\tau\Psi_a(\tau)\Psi_b^\dagger(0)\rangle$.
For $s,t=\pm1$ the transition energies and integrated spectral matrices are

```math
\begin{aligned}
x_s &= E_s-E_D=U/2+sR,\qquad \omega_{st}=t x_s,
\\ W_{st} &= \frac{p_s+p_D}{2}
\left[\mathbf{1}+\frac{st}{R}
\begin{pmatrix}\xi&-\eta\\-\eta^*&-\xi\end{pmatrix}\right],
\\ G(z)&=\sum_{s,t}\frac{W_{st}}{z-\omega_{st}} .
\end{aligned}
```

The four contributions are stored separately without broadening or a
weight cutoff. At $\phi=\pi/2$, $x_-=0$ and $x_+=1$ in the chosen units.
The two zero-energy contributions add to
$2\mathbf{1}/(3+e^{-20})$. Dropping either one would give a spurious
anomalous pole. The other two transitions give
$E_\ast G_{12}(i\pi/\beta)=0.208196295929973+0.156147221947480i$.

## Reading the data

The leading axis is the phase index $j$, except for the common Matsubara
grid $\omega_n=(2n+1)\pi/\beta$, $n=-50,\ldots,49$. Matrix indices follow
the spinor above. Energies and frequencies are in units of $E_\ast$,
Green functions in $E_\ast^{-1}$, current in $I_\ast$ and angles in radians.

| HDF5 path | Shape | Contents |
|---|---:|---|
| `phase/phi`, `phase/eta` | 7 | Phase difference and complex induced pairing strength |
| `levels/energy`, `levels/probability` | 7 × 4 | Lower singlet, spin up, spin down, upper singlet |
| `levels/gap` | 7 | Signed $E_D-E_-$ |
| `thermo/E`, `thermo/F`, `thermo/S`, `thermo/C` | 7 | Thermal averages and response |
| `local/n_d`, `local/double` | 7 | $\langle n_d\rangle$ and $\langle n_\uparrow n_\downarrow\rangle$ |
| `local/pair`, `local/current` | 7 | Complex $\langle P\rangle$ and real $I/I_\ast$ |
| `spectral/omega` | 7 × 4 | $x_-,-x_-,x_+,-x_+$ in that order |
| `spectral/weight` | 7 × 4 × 2 × 2 | Hermitian, positive semidefinite $W_{st}$ |
| `green/index`, `green/omega` | 100 | Integer $n$ and real $\omega_n$ |
| `green/nambu` | 7 × 100 × 2 × 2 | Complex $G(i\omega_n)$ |

## Accuracy and independent checks

The [analytic solution](../../packe/junction.py) is evaluated at 40 and
80 decimal digits. The maximum absolute change before rounding was below
$1.57\times10^{-40}$. Both evaluations must agree to $10^{-30}$ and yield
identical binary64 components. Each dataset records `unit`, `precision_change`
and `estimated_abs_error`: one binary64 spacing at the largest magnitude
plus $10^{-30}$, or zero for integer indices. For the Nambu matrix the
estimate is $8.88\times10^{-16}/E_\ast$. These estimates cover numerical
precision for the specified atom. Finite superconducting gaps would change
the physical problem.

The [validation report](validation.json) gives maximum absolute differences:

| Calculation | Energies | Pair amplitude | Current | Nambu matrix |
|---|---:|---:|---:|---:|
| Fock-space ED | $1.11\times10^{-16}$ | $1.67\times10^{-16}$ | $8.33\times10^{-17}$ | $3.12\times10^{-15}$ |
| NRG Ljubljana | $3.33\times10^{-16}$ | $1.93\times10^{-16}$ | $1.53\times10^{-16}$ | $2.36\times10^{-15}$ |

**Fock-space ED** constructs the fermion matrices directly, diagonalizes
the even sector and keeps the odd states in the spin basis. It checks all
four residues separately and all 100 frequencies. The [tests](../../tests/test_junction.py)
also differentiate $\ln Z$ with respect to phase and temperature, check
the spectral moments and recover the unpaired and noninteracting limits.

**NRG Ljubljana** uses the [native initializer](../../packe/nrg.py) with
complex coefficients and `SPSU2` spin symmetry. To run one iteration, add
two decoupled orbitals with zero Hamiltonian and keep all 64 states. Check
the full spectrum in each spin sector. The auxiliary sites multiply $Z$ by
16, so add $T\ln 16$ to the reported free energy and subtract $\ln 16$
from the entropy. The local observables need no subtraction.

The full-density-matrix calculation evaluates all four components directly
at the 50 positive Matsubara frequencies. In the
[NRG convention](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/docs/docs/howto-superconducting.md#operators),
`A_d` and `Ac_d` represent $d^\dagger_\uparrow$ and $-d_\downarrow$ in the
spin-up creation branch. The first operator is conjugated, so `A_d-Ac_d`
gives $-G_{12}$ and `Ac_d-A_d` gives $-G_{21}$. The measured pair amplitude
is `Ix_d` minus $i$ times `Iy_d`. It gives the current independently via
$I=(4e/\hbar)\mathrm{Im}[\Gamma_R e^{i\phi}\langle P\rangle^*]$.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify sc-001
python -m packe generate sc-001 --output runs/sc-001.h5
python -m packe verify sc-001 --reference runs/sc-001.h5
```

For the seven native checks, use the same [pinned source and CMake configuration](../kondo-001/#reproduction)
through the configure step, with `SYM_MORE=ON`. Build and run:

```sh
cmake --build runs/build --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build/nrginit++:$PWD/runs/build/c++:$PATH"
python -m packe verify sc-001 --nrg --report runs/sc-001-check.json
```

Inputs and raw outputs are kept under `runs/sc-001/nrg-*/<j>/`. In the
report, `<j>/param` identifies each phase; all other inputs are shared.

## Comparing another solver

Supply one of these whitespace-separated tables. Use all seven phases in
increasing order. For the Nambu matrix, list all 100 frequencies or all 50
positive frequencies in increasing order **within each phase**.

```text
# junction.dat
# phi   E_D-minus-E_lower   Re<P>   Im<P>   I/I_star

# nambu.dat
# phi   omega_n   ReG11 ImG11   ReG12 ImG12   ReG21 ImG21   ReG22 ImG22
```

```sh
python -m packe compare sc-001 junction.dat --atol 1e-10
python -m packe compare sc-001 nambu.dat --atol 1e-10
```

The absolute grid tolerance is $10^{-13}$. The default solver tolerance
of $10^{-12}$ applies to absolute differences, using the complex modulus
for each pair amplitude or matrix element.
