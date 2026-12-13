# quench-001 · A sudden gate shift of an Anderson impurity

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

The forward quench raises the impurity level of [siam-001](../siam-001/)
by $4E_\ast$. The reverse quench starts from a fresh thermal state at the
upper gate setting. Both protocols test coherent charge oscillations, the
phase of the thermal Loschmidt amplitude and the probabilities of individual
work values. In the forward direction, negative work has probability
$3.12\times10^{-11}$ but accounts for **8.78%** of the Jarzynski average.

## Hamiltonian and preparation

Use the [TRIQS discrete-bath Anderson model](https://github.com/TRIQS/benchmarks/blob/e51cbe48ac0e7106c5b9e0b1b80e17af58e4548f/SIAM_Discrete_Bath/model.py)
for the lower gate setting. The two bath orbitals are part of the closed
system. With $n_\sigma=d^\dagger_\sigma d_\sigma$ and
$n_d=n_\uparrow+n_\downarrow$, the grand-canonical generator is

$$
\begin{aligned}
K(\epsilon_d)={}&\epsilon_d n_d+U n_\uparrow n_\downarrow
 -h(n_\uparrow-n_\downarrow)\\
 &+\sum_{j=0}^1\sum_{\sigma=\uparrow,\downarrow}
 \left[E_j b^\dagger_{j\sigma} b_{j\sigma}
 +V_j(d^\dagger_\sigma b_{j\sigma}+b^\dagger_{j\sigma}d_\sigma)\right].
\end{aligned}
$$

Energies are relative to the chemical potential. Use the empty state as the
energy zero for **both** Hamiltonians. In units of $E_\ast$ set
$U=5$, $h=0.2$, $(E_0,E_1)=(0,4)$ and $(V_0,V_1)=(2,5)$.
The field is local and gives a spin splitting $2h$. Denote the two generators
by $K_A=K(-2)$ and $K_B=K(2)$. Only the gate changes.

| Direction | Initial $K_i$ | Final $K_f$ | $\delta\epsilon/E_\ast$ |
|---|---|---|---:|
| 0, forward | $K_A$ | $K_B$ | 4 |
| 1, reverse | $K_B$ | $K_A$ | −4 |

Set $\hbar=k_B=1$ and $\beta E_\ast=5$. In each direction
$\rho_i=e^{-\beta K_i}/Z_i$ includes **all** particle numbers. At $t=0$
switch instantaneously to $K_f$ and evolve unitarily. Particle numbers of
each spin are conserved. Consequently using the grand-canonical generators
instead of the Hamiltonians changes neither the work differences nor the
number observables below.

## Charge dynamics

For $O=n_\uparrow,n_\downarrow,n_\uparrow n_\downarrow$ use

```math
\langle O(t)\rangle=\mathrm{Tr}\!\left[\rho_i e^{iK_f t} O e^{-iK_f t}\right].
```

Let $a$ label initial eigenstates, $b,c$ final eigenstates, and
$S_{ba}=\langle b_f|a_i\rangle$. Put $p_a=e^{-\beta E_a^i}/Z_i$. In the
final basis the initial density matrix is $`R=S\,\mathrm{diag}(p_a)S^\dagger`$.
All matrices can be chosen real. Within each conserved sector the final
energies are nondegenerate, so

$$
\langle O(t)\rangle=\sum_b R_{bb}O_{bb}
 +2\sum_{b>c}R_{bc}O_{cb}\cos[(E_b^f-E_c^f)t].
$$

Both sums include all sectors. The first term is the infinite-time average.
The finite system exhibits recurrences; it need not approach the thermal
state of $K_f$. For example, the forward mean occupation is $0.774689099121$,
whereas the thermal occupation at the final gate is $0.781341567429$.

| Direction | $tE_\ast/\hbar$ | $\langle n_d(t)\rangle$ | $\langle n_\uparrow n_\downarrow\rangle_t$ | Echo $L(t)$ |
|---|---:|---:|---:|---:|
| Forward | 0 | 1.141024442826 | 0.295382649600 | 1.000000000000 |
| Forward | 0.1 | 0.964599812404 | 0.200967722471 | 0.940132845923 |
| Forward | 1 | 0.858932451411 | 0.118530479517 | 0.770759060599 |
| Forward | 10 | 0.663326760939 | 0.088974719058 | 0.572029290495 |
| Reverse | 0 | 0.781341567429 | 0.121637228541 | 1.000000000000 |
| Reverse | 0.1 | 0.943435999128 | 0.187717852765 | 0.941629923469 |
| Reverse | 1 | 0.938741964321 | 0.172958887647 | 0.811393671647 |
| Reverse | 10 | 0.921890160483 | 0.180615801776 | 0.769492554049 |

## Work and Loschmidt echo

Measure the energy of the **entire** system immediately before and after the
quench. Positive work means energy supplied to the system. The distribution
and its Fourier transform are

```math
\begin{aligned}
P(W)&=\sum_{a,b}p_a |S_{ba}|^2\,\delta(W-E_b^f+E_a^i),
\\ G(t)&=\mathrm{Tr}\!\left[\rho_i e^{iK_i t}e^{-iK_f t}\right]
     =\int dW\,P(W)e^{-iWt},\qquad L(t)=|G(t)|^2 .
\end{aligned}
```

The thermal trace precedes the modulus squared. At $tE_\ast/\hbar=1$,
$G_{\rm F}=-0.657287405467+0.582007153920i$ and
$G_{\rm R}=-0.648911381894-0.624746100504i$. A constant added to $K_f$
shifts the work and changes the phase of $G$ while leaving the echo invariant.

Although $`K_f-K_i=\delta\epsilon\,n_d`$, the two energy measurements
do not measure the initial dot charge: $[K_i,n_d]\ne0$. The first two
work moments do reduce to charge moments because $[\rho_i,K_i]=0$:

```math
\langle W\rangle=\delta\epsilon\,\langle n_d\rangle_i,\qquad
\langle W^2\rangle=(\delta\epsilon)^2
 \left[\langle n_d\rangle_i+2\langle n_\uparrow n_\downarrow\rangle_i\right].
```

In particular, raising the gate can give **negative** work. The forward
support extends from $-19.405240604816$ to $27.408111093572$ in units of
$E_\ast$. The most probable line, at the ground-state energy difference
$3.841378092590$, has probability $0.809008961441$.

| Quantity | Forward | Reverse |
|---|---:|---:|
| $\Delta F/E_\ast$ | 3.856926960170 | −3.856926960170 |
| $\langle W\rangle/E_\ast$ | 4.564097771305 | −3.125366269717 |
| $\mathrm{Var}(W)/E_\ast^2$ | 6.877647406385 | 6.625942072279 |
| $(\langle W\rangle-\Delta F)/E_\ast$ | 0.707170811135 | 0.731560690453 |

Here $F=-\ln Z/\beta$ and $\Delta F=F_f-F_i$. Exchanging the initial
and final states preserves the squared overlap. Their Boltzmann weights
give the Crooks relation line by line, and summing gives the Jarzynski
equality:

$$
\frac{P_{\rm F}(W)}{P_{\rm R}(-W)}
 =e^{\beta(W-\Delta F_{\rm F})},\qquad
\left\langle e^{-\beta(W-\Delta F)}\right\rangle=1.
$$

The ratio refers to the **masses** of the two lines. Keeping $h$ fixed
is sufficient for this sudden switch. Reversing the field as well would
relabel the two spins and leave the work probabilities unchanged.
See [Talkner, Lutz and Hänggi](https://doi.org/10.1103/PhysRevE.75.050102)
for the quantum work convention.

The smallest reverse probability is $6.97\times10^{-59}$. Discarding
forward lines of mass below $10^{-12}$ removes only $3.91\times10^{-12}$
of the total probability but 3.84% of the exponential average. Without
renormalization this would give $\Delta F/E_\ast=3.864759724479$.

## Reading the data

The leading axis of each two-dimensional array is 0 for forward and 1 for
reverse. Equilibrium data use the same order, $A$ then $B$. The time grid
contains zero and $tE_\ast/\hbar=10^{j/40}$ for $j=-80,\ldots,40$.

| HDF5 path | Shape | Contents |
|---|---:|---|
| `levels/N_up`, `levels/N_down` | 64 | Total particle numbers in the two spin sectors |
| `levels/energy` | 2 × 64 | Increasing $N_\uparrow$, then $N_\downarrow$, then energy |
| `thermo/E`, `thermo/F`, `thermo/S`, `thermo/C` | 2 | Equilibrium thermodynamics of the full system |
| `dynamics/time` | 122 | Common sampling times in $\hbar/E_\ast$ |
| `dynamics/n_up`, `dynamics/n_down`, `dynamics/n_d`, `dynamics/double` | 2 × 122 | Impurity occupations and double occupancy |
| `dynamics/amplitude`, `dynamics/echo` | 2 × 122 | Complex $G(t)$ and real $L(t)$ |
| `cosine/omega` | 2 × 169 | Zero followed by positive final-state energy differences |
| `cosine/n_up`, `cosine/n_down`, `cosine/double` | 2 × 169 | Signed coefficients; column zero is the time average |
| `work/omega`, `work/weight` | 2 × 399 | Increasing signed work values and probability masses |
| `work/delta_F`, `work/mean`, `work/dissipated`, `work/variance` | 2 | Free-energy change, mean work, mean dissipated work and variance |

Energies are in $E_\ast$, the variance in $E_\ast^2$. The
[star-basis ED](../../packe/quench.py) uses the [same bit order](../siam-001/#spectral-representation)
as `siam-001`. In each sector, the cosine terms follow increasing $b$,
then increasing $c\lt b$, retaining repeated frequencies. The 16 sectors
have dimensions $d_s=\binom{3}{N_\uparrow}\binom{3}{N_\downarrow}$,
so $\sum_s d_s(d_s-1)/2=168$ and $\sum_s d_s^2=400$. Two work transitions,
in sectors $(3,0)$ and $(0,3)$, have exactly the same work
$W=\delta\epsilon$. Adding their masses leaves 399 lines per direction.
There is no broadening or probability cutoff.

The logarithmic time grid samples the dynamics. To resolve the late
oscillations on a denser grid, evaluate the finite sums directly:

```python
import h5py
import numpy as np

t = np.linspace(0, 10, 1001)
with h5py.File("problems/quench-001/reference.h5") as f:
    i = 0  # forward
    charge = f["cosine/n_up"][i] + f["cosine/n_down"][i]
    n_d = np.cos(np.outer(t, f["cosine/omega"][i])) @ charge
    G = np.exp(-1j * np.outer(t, f["work/omega"][i])) @ f["work/weight"][i]
    echo = abs(G)**2
```

## Numerical accuracy

The 40- and 80-decimal-digit calculations must agree to $10^{-30}$ before
rounding and give identical binary64 components. The largest absolute
change was $1.95\times10^{-39}$. The work probabilities must also agree to
$10^{-30}$ **relative** precision; their largest relative change was
$6.29\times10^{-37}$. These checks precede storage in HDF5.

Each dataset has `unit`, `precision_change` and `estimated_abs_error`.
The estimate is one binary64 spacing at the largest magnitude plus
$10^{-30}$, or zero for integer labels. It is $2.22\times10^{-16}$ for
$n_d(t)$ and $G(t)$, and $3.55\times10^{-15}E_\ast$ for the work values.
For `work/weight`, `estimated_rel_error` is $2^{-53}+10^{-30}$, about
$1.11\times10^{-16}$. Errors in phases computed from the rounded frequencies
can grow with time. The tabulated curves were evaluated before rounding.

An independent binary64 calculation groups the orbitals by spin, with
the dot between the bath orbitals in each group. It propagates the
64 initial eigenstates in the full Fock space. Across both directions,
the largest errors were $1.29\times10^{-14}$ in the occupation and
$5.31\times10^{-14}$ in the complex amplitude. The [tests](../../tests/test_quench.py)
also check the unchanged gate, the isolated dot and the noninteracting
limit using a product of one-particle determinants.

## NRG Ljubljana

The [native calculation](../../packe/nrg.py) uses
[time-dependent NRG](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/docs/docs/tdnrg.md)
on the [exact two-site chain](../siam-001/#cross-checks) with `QSZ` symmetry.
The common $4E_\ast$ bath energy offset cancels in $W$ and $\Delta F$.
Both gate settings retain all 64 states. For each direction the first
run writes the initial full density matrix and eigenvectors to a checkpoint;
the second evolves that state in the final basis. There is no damping.
With `tdnrg_bins=1000000` per decade, the native output resolves all
399 work lines, including the line at zero.

| Maximum absolute error | Forward | Reverse |
|---|---:|---:|
| $\langle n_d(t)\rangle$ | $1.04\times10^{-14}$ | $1.13\times10^{-14}$ |
| $G(t)$ | $1.34\times10^{-14}$ | $1.76\times10^{-14}$ |
| $W/E_\ast$ | $2.75\times10^{-14}$ | $2.75\times10^{-14}$ |
| Probability mass | $4.72\times10^{-16}$ | $7.77\times10^{-16}$ |
| Log probability | $2.84\times10^{-12}$ | $3.01\times10^{-12}$ |
| Normalized Jarzynski average | $5.55\times10^{-16}$ | $4.44\times10^{-16}$ |

The maximum residual of the logarithmic Crooks relation is
$1.07\times10^{-13}$. The native tolerance is $10^{-12}$ in absolute
value, with an additional $10^{-10}$ test on log probabilities. The
[report](validation.json) records input hashes and errors. The solver
prints 11 significant digits for times in the occupation tables; the
verifier checks those labels against the rounded 17-digit echo times,
then compares the latter to the specified grid within $10^{-13}$.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify quench-001
python -m packe generate quench-001 --output runs/quench-001.h5
python -m packe verify quench-001 --reference runs/quench-001.h5
```

For the four native runs, follow the [pinned source and CMake instructions](../kondo-001/#reproduction)
through the configure step, then run:

```sh
cmake --build runs/build --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build/nrginit++:$PWD/runs/build/c++:$PATH"
python -m packe verify quench-001 --nrg --report runs/quench-check.json
```

Inputs, logs, checkpoints and outputs are preserved under `runs/quench-001/nrg-*/`.

## Comparing another solver

Supply a whitespace-separated table with the forward block (direction 0)
followed by the reverse block (direction 1). For dynamics include all 122
times per block in increasing order, including zero. For work supply all
399 distinct lines per block in increasing **signed** work order. Combine
exactly coincident lines before comparison.

```text
# dynamics.dat
# direction t n_up n_down double ReG ImG echo

# work.dat
# direction W p
```

```sh
python -m packe compare quench-001 dynamics.dat --atol 1e-12
python -m packe compare quench-001 work.dat --atol 1e-10
```

Give positive masses $p$, not logarithms or probability densities.
The work tolerance applies to absolute differences of $W/E_\ast$ and
$\ln p$. The dynamics tolerance applies to absolute differences of the
observables, using the complex modulus for $G$. The absolute time-grid
tolerance is $10^{-13}$.
