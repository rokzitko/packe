# holstein-001 · The Anderson–Holstein atom

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

A spin-degenerate level couples to one harmonic oscillator. Adding an electron
shifts the oscillator equilibrium and produces a ladder of vibrational sidebands.
The charge is conserved, yet its thermal fluctuations give most of the static
displacement susceptibility. Both effects can be calculated with the full
oscillator Hilbert space, providing a check on finite phonon cutoffs.

## Hamiltonian and ensemble

Let $n_\sigma=d^\dagger_\sigma d_\sigma$, $n_d=n_\uparrow+n_\downarrow$,
$q=n_d-1$ and $X=b+b^\dagger$, with $[b,b^\dagger]=1$. The grand-canonical
generator is the [Anderson–Holstein Hamiltonian of Hewson and Meyer](https://doi.org/10.1088/0953-8984/14/3/312)
without the conduction band or hybridization:

$$
K=\epsilon_d n_d+U n_\uparrow n_\downarrow+\omega_0 b^\dagger b+gqX.
$$

There is no oscillator zero-point term. The field and chemical potential
are zero, $k_B=\hbar=1$, and the exact parameters are

$$
(\epsilon_d,U,\omega_0,g)/E_\ast=(-0.33,0.6,0.25,0.3),\qquad \beta E_\ast=12.
$$

With $\alpha=g/\omega_0=1.2$ and $`E_p=g^2/\omega_0=0.36\,E_\ast`$, completing
the square gives

$$
K=\omega_0(b^\dagger+\alpha q)(b+\alpha q)
  -E_p+(\epsilon_d+E_p)n_d+(U-2E_p)n_\uparrow n_\downarrow .
$$

Thus $`U_{\mathrm{eff}}=-0.12\,E_\ast`$ despite the bare repulsion.
For dot state $a$ the levels are $e_a+j\omega_0$, $j=0,1,\ldots$.
The trace includes all four charge and spin states. Each probability $p_a$
includes the entire oscillator ladder for **one** dot state:

$$
Z_d=\sum_a e^{-\beta e_a},\qquad
Z=\frac{Z_d}{1-e^{-\beta\omega_0}},\qquad p_a=e^{-\beta e_a}/Z_d.
$$

| Dot state $a$ | $e_a/E_\ast$ | $p_a$ |
|---|---:|---:|
| Empty | $-0.36$ | 0.224729915289 |
| Up | $-0.33$ | 0.156788741657 |
| Down | $-0.33$ | 0.156788741657 |
| Double | $-0.42$ | 0.461692601396 |

The oscillator occupation in the original basis is
$\langle b^\dagger b\rangle=N_B+\alpha^2\langle q^2\rangle$,
where $N_B=(e^{\beta\omega_0}-1)^{-1}$. In the same basis
$\langle X\rangle=-2\alpha\langle q\rangle$,
$\langle Xq\rangle=-2\alpha\langle q^2\rangle$ and
$\langle X^2\rangle=1+2N_B+4\alpha^2\langle q^2\rangle$.

| Quantity | Value |
|---|---:|
| $E/E_\ast=\langle K\rangle/E_\ast$ | $-0.365195307461$ |
| $F/E_\ast=-\ln Z/(\beta E_\ast)$ | $-0.488660429603$ |
| $S=\beta(E-F)$ | $1.481581465703$ |
| $C=\beta^2(\langle K^2\rangle-E^2)$ | $0.728056372986$ |
| $\langle n_d\rangle$ | $1.236962686106$ |
| $\langle n_\uparrow n_\downarrow\rangle$ | $0.461692601396$ |
| $\langle b^\dagger b\rangle$ | $1.040844120518$ |
| $\langle X\rangle$ | $-0.568710446655$ |
| $\langle X^2\rangle$ | $5.058585089089$ |
| $\langle Xq\rangle$ | $-1.647414040045$ |

## Electronic sidebands

Define $G_\sigma(\tau)=-\langle T_\tau d_\sigma(\tau)d^\dagger_\sigma(0)\rangle$.
For electron addition, let $\ell$ be the final minus initial oscillator
quantum number in the displaced bases. The thermally averaged squared overlap
is the [oscillator factor of Maier, Schmidt and Komnik, Eq. (19)](https://doi.org/10.1103/PhysRevB.83.085401):

```math
C_\ell=e^{-\mu+\ell\beta\omega_0/2}
I_{\lvert\ell\rvert}\!\left(2\alpha^2\sqrt{N_B(1+N_B)}\right),\qquad
\mu=\alpha^2(1+2N_B).
```

Here $I_k$ is the modified Bessel function of the first kind.
Detailed balance gives $C_{-\ell}=e^{-\ell\beta\omega_0}C_\ell$.
Write $p_0,p_1,p_2$ for the empty, **per-spin** single and double probabilities.
For either spin, $r=0,1$ is the occupation of the opposite spin. The addition
and removal parts of the Lehmann sum sample opposite sidebands:

$$
\begin{aligned}
x_{r\ell}&=\epsilon_d+E_p+rU_{\mathrm{eff}}+\ell\omega_0,\\
W_{r\ell}&=p_r C_\ell+p_{r+1}C_{-\ell},\\
G_\sigma(z)&=\sum_{r=0}^1\sum_{\ell=-\infty}^{\infty}
             \frac{W_{r\ell}}{z-x_{r\ell}}.
\end{aligned}
$$

The two central poles are at $`0.03\,E_\ast`$ and $`-0.09\,E_\ast`$.
The weights are integrated areas of delta functions, with no broadening.

| $\ell$ | $C_\ell$ | $W_{0\ell}$ | $W_{1\ell}$ |
|---:|---:|---:|---:|
| −2 | 0.000602339998 | 0.038235231663 | 0.112286341875 |
| −1 | 0.016268058318 | 0.054887061842 | 0.153409946013 |
| 0 | 0.227712647064 | 0.086876623277 | 0.140836023786 |
| 1 | 0.326752686017 | 0.075981751842 | 0.058741984638 |
| 2 | 0.243001298711 | 0.054704101405 | 0.038377963767 |

At the first positive fermionic frequency,
$E_\ast G_\sigma(i\pi/\beta)=0.380565435917-1.698260951191i$.

## Connected displacement susceptibility

Use the positive imaginary-time correlation of $\delta X=X-\langle X\rangle$.
In the displaced basis $X$ is the sum of a free oscillator coordinate and
the conserved operator $-2\alpha q$. For $\nu_m=2\pi m/\beta$ this gives

```math
\begin{aligned}
\chi_X(i\nu_m)
&=\int_0^\beta d\tau\,e^{i\nu_m\tau}\langle T_\tau\delta X(\tau)\delta X(0)\rangle
\\ &=\frac{2\omega_0}{\nu_m^2+\omega_0^2}
 +4\beta\alpha^2\left(\langle q^2\rangle-\langle q\rangle^2\right)\delta_{m0}.
\end{aligned}
```

The oscillator contributes $8/E_\ast$ at zero frequency. The charge variance
adds $43.564345487665/E_\ast$ even after subtracting the disconnected part.
Thus $E_\ast\chi_X(0)=51.564345487665$, whereas
$E_\ast\chi_X(i2\pi/\beta)=1.485196991940$. Extrapolating the nonzero
frequencies to zero misses the charge term. A static force $K\to K-hX$
gives an independent check: $\beta^{-1}\partial_h^2\ln Z$ at $h=0$ yields
the full connected value.

## Reading the data

Energies and frequencies are in units of $E_\ast$, $G_\sigma$ and $\chi_X$
in $E_\ast^{-1}$. All other quantities are dimensionless.

| HDF5 path | Shape | Contents |
|---|---:|---|
| `levels/energy`, `levels/probability` | 4 | Ladder bottoms $e_a$ and probabilities $p_a$ in the order empty, up, down, double |
| `thermo/E`, `thermo/F`, `thermo/S`, `thermo/C` | scalar | Thermodynamics of the atom including the oscillator |
| `local/n_d`, `local/double`, `local/n_ph` | scalar | Total dot occupation, double occupation and bare phonon number |
| `local/X`, `local/X2`, `local/Xq` | scalar | Averages of $X$, $X^2$ and $Xq$ |
| `spectral/sideband`, `spectral/factor` | 81 | Signed $\ell=-40,\ldots,40$ and $C_\ell$ |
| `spectral/omega`, `spectral/weight` | 2 × 81 | $x_{r\ell}$ and $W_{r\ell}$, rows $r=0,1$ |
| `spectral/tail_bound` | scalar | Upper bound on omitted spectral weight per spin |
| `green/index`, `green/omega` | 100 | $n=-50,\ldots,49$ and $\omega_n=(2n+1)\pi/\beta$ |
| `green/up`, `green/down` | 100 | Complex $G_\sigma(i\omega_n)$ |
| `phonon/index`, `phonon/omega`, `phonon/chi` | 50 | $m=0,\ldots,49$, $\nu_m$ and real $\chi_X(i\nu_m)$ |

## Numerical accuracy

The [analytic calculation](../../packe/holstein.py) limits the **change** in
oscillator quantum number to $\lvert\ell\rvert\le L=40$ only in the electronic
spectrum and Green function. To bound the omitted weight, write $\ell$ as
the difference of independent Poisson variables of means
$\alpha^2(1+N_B)$ and $\alpha^2 N_B$. Their sum has mean $\mu$ and bounds
$\lvert\ell\rvert$. Since $p_0+2p_1+p_2=1$, the two-sided tail is the same
for $C_\ell$ and for the sum over both rows of $W_{r\ell}$. Bounding the
successive Poisson probabilities by a geometric series gives

$$
\sum_{r,\lvert\ell\rvert>L} W_{r\ell}
\le B_L=\frac{e^{-\mu}\mu^{L+1}}{(L+1)!}\frac{1}{1-\mu/(L+2)}.
$$

Here $B_{40}\lt 1.172\times10^{-42}$. The error in $G_\sigma(i\omega_n)$ is at
most $B_{40}/\lvert\omega_n\rvert\lt 4.48\times10^{-42}/E_\ast$. The retained
weights are not renormalized.

All 24 datasets agree at 40 and 80 decimal digits to within
$8.23\times10^{-40}$ before rounding and give identical binary64 components.
Each dataset records `unit`, `precision_change` and `estimated_abs_error`.
The estimate is one binary64 spacing at the largest magnitude plus the
precision tolerance of $10^{-30}$, or zero for integer labels.
For the tiny tail bound itself the tolerance is relative. The estimates for
$G_\sigma$ and $\chi_X$ are $2.22\times10^{-16}/E_\ast$ and
$7.11\times10^{-15}/E_\ast$, respectively.

The solver checks the first three spectral moments against
$\langle(\epsilon_d+U n_{\bar\sigma}+gX)^k\rangle$ for $k=0,1,2$.
The [tests](../../tests/test_holstein.py) also check the Fermi-weighted
occupation, Fourier transform the unsummed imaginary-time expression,
differentiate the partition function and recover the decoupled atom and
the coincident poles at $U=2E_p$.

## Phonon cutoff study

Independent exact diagonalization (ED) uses the **bare** number states
$0,\ldots,N_{\mathrm{ph}}$ in each dot sector. It evaluates electron matrix
elements from overlaps of eigenvectors in adjacent sectors. For the static
response it includes the thermal variance of diagonal displacement matrix
elements. At $N_{\mathrm{ph}}=32$, ED agrees with the infinite oscillator
within $2.00\times10^{-15}/E_\ast$ for $G$ and $2.85\times10^{-14}/E_\ast$
for $\chi_X$.

The [NRG Ljubljana calculation](../../packe/nrg.py) uses the
[native oscillator basis](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/docs/docs/nrginit-workflow.md#L232-L244)
with charge U(1) and spin SU(2) symmetry (`QS`). Two decoupled zero-energy
orbitals allow one iteration with all $64(N_{\mathrm{ph}}+1)$ states retained.
They multiply $Z$ by 16, so add $T\ln16$ to the reported free energy and
subtract $\ln16$ from the entropy. The verifier checks the full spectrum
in every charge and spin sector against ED at the same cutoff.

The full-density-matrix calculation evaluates `A_d-A_d` per spin at the
50 positive frequencies and `displ-displ` at the 50 nonnegative frequencies.
The [native bosonic convention](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/c++/algo_FDM.hpp#L293-L308)
includes an overall minus sign and the disconnected term. For native output
$D_m$ the conversion is $\chi_X(i\nu_m)=-D_m-\beta\langle X\rangle^2\delta_{m0}$,
using the displacement from the same run.

The [recorded errors](validation.json) below are maxima against the
**infinite oscillator**, in the stated units. The energy column compares
the four ladder bottoms.

| $N_{\mathrm{ph}}$ | States | Energy | $G_\sigma$ | $\chi_X$ |
|---:|---:|---:|---:|---:|
| 8 | 576 | $3.18\times10^{-5}$ | $1.34\times10^{-3}$ | $2.49\times10^{-1}$ |
| 16 | 1088 | $1.27\times10^{-12}$ | $3.24\times10^{-9}$ | $1.40\times10^{-6}$ |
| 24 | 1600 | $1.11\times10^{-16}$ | $2.16\times10^{-14}$ | $6.11\times10^{-13}$ |
| 32 | 2112 | $1.11\times10^{-16}$ | $2.95\times10^{-14}$ | $7.11\times10^{-15}$ |

At cutoff 16 the ladder bottoms are already accurate to about $10^{-12}$
while the static response still differs by $1.40\times10^{-6}$. At matched
cutoffs the largest NRG–ED differences across all four runs are
$5.33\times10^{-15}$ in the spectrum and $6.82\times10^{-13}$ in the
observables. The latter occurs in the static response at cutoff 16, where
the accumulation of many positive terms is sensitive to summation order.
The solver tolerance of $10^{-12}$ applies at every matched
cutoff and against the infinite oscillator at the finest cutoff.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify holstein-001
python -m packe generate holstein-001 --output runs/holstein-001.h5
python -m packe verify holstein-001 --reference runs/holstein-001.h5
```

For the four native checks, follow the [pinned source and CMake instructions](../kondo-001/#reproduction)
through the configure step, then run:

```sh
cmake --build runs/build --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build/nrginit++:$PWD/runs/build/c++:$PATH"
python -m packe verify holstein-001 --nrg --report runs/holstein-001-check.json
```

Inputs and raw outputs are kept under `runs/holstein-001/nrg-*/<Nph>/`.
The report records the shared input hashes and a `param` hash for each cutoff.

## Comparing another solver

Use separate whitespace-separated tables in increasing frequency order.
For electrons include all 100 frequencies or the 50 positive ones. For the
displacement include all 50 nonnegative frequencies, including the connected
static value. The first column is the real frequency coordinate in each case.

```text
# electrons.dat
# omega_n  ReG_up  ImG_up  ReG_down  ImG_down

# displacement.dat
# nu_m     ReChi_X  ImChi_X
```

```sh
python -m packe compare holstein-001 electrons.dat --atol 1e-10
python -m packe compare holstein-001 displacement.dat --atol 1e-10
```

The absolute grid tolerance is $10^{-13}$. The solver tolerance (default
$10^{-12}$) applies to the complex modulus of each difference.
