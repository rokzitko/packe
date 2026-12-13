# soc-001 · A spin-mixing dimer with a circulating current

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

In the [TRIQS Dimer_SOC benchmark](https://github.com/TRIQS/benchmarks/blob/e51cbe48ac0e7106c5b9e0b1b80e17af58e4548f/Dimer_SOC/model.py),
the two impurity sites and their bath orbitals form a closed loop. The
impurity hopping has an imaginary part even for spin-conserving hops, with
the **same sign for both spins**. This breaks time-reversal symmetry and
produces an equilibrium particle current. The complex off-diagonal Green
functions distinguish the two hopping directions. They also make this a
test of matrix multiplication order in the self-energy.

## Hamiltonian and ensemble

Use the order $(0\uparrow,1\uparrow,0\downarrow,1\downarrow)$ for both
annihilation-operator columns $d$ (impurity) and $b$ (bath). Let
$\psi_m=(d_{m\uparrow},d_{m\downarrow})^T$ be the spinor at site $m=0,1$,
$n_{m\sigma}=d^\dagger_{m\sigma}d_{m\sigma}$, $n_m=\sum_\sigma n_{m\sigma}$
and $N^d_\sigma=\sum_m n_{m\sigma}$. The grand-canonical generator is

```math
\begin{aligned}
K &= d^\dagger h_d d + H_{\mathrm{int}} + b^\dagger h_b b
    + V(d^\dagger b + b^\dagger d),
\\ d^\dagger h_d d &= \sum_m(\epsilon_m-\mu)n_m + L + L^\dagger,
\\ L &= \psi_0^\dagger[-t\,\mathbf 1_2-i\alpha(\mathbf 1_2+\sigma_x)]\psi_1,
\\ h_b &= \mathbf 1_2\otimes\begin{pmatrix}E_0&-t_b\\-t_b&E_1\end{pmatrix},
\\ H_{\mathrm{int}} &= U N^d_\uparrow N^d_\downarrow
    + U_\parallel\sum_\sigma n_{0\sigma}n_{1\sigma}.
\end{aligned}
```

Here $\sigma_x$ is a Pauli matrix. The parameter `a` in TRIQS is $i\alpha$.
Subtract $\mu$ only from the impurity energies. Each impurity couples to
its own bath orbital. All four opposite-spin pairs cost $U$ each, including
those on different sites; the two parallel-spin pairs cost $U_\parallel$ each.

| Parameter | Exact value |
|---|---:|
| $(\epsilon_0,\epsilon_1,\mu)/E_\ast$ | $(0,0.1,0.25)$ |
| $(t,\alpha,V)/E_\ast$ | $(1,1,1)$ |
| $(E_0,E_1,t_b)/E_\ast$ | $(0.2,0.15,0.1)$ |
| $(U,U_\parallel)/E_\ast$ | $(1,0.3)$ |
| $\beta E_\ast$ | $5$ |

Set $k_B=\hbar=1$ and the vacuum energy to zero. The trace in
$`Z=\mathrm{Tr}\,e^{-\beta K}`$ includes all 256 states. The thermodynamics
$E=\langle K\rangle$, $F=-\ln Z/\beta$, $S=\beta(E-F)$ and
$C=\beta^2(\langle K^2\rangle-E^2)$ include the bath.

The one-body density matrix is $\rho_{ij}=\langle d_j^\dagger d_i\rangle$,
where $i,j=0,\ldots,3$ index the spin-orbital column. Define
$D_m=n_{m\uparrow}n_{m\downarrow}$ and
$S_m^x=(d_{m\uparrow}^\dagger d_{m\downarrow}+\mathrm{H.c.})/2$.
The particle current is positive from impurity site 0 to site 1. Inserting a
phase by $L\to e^{i\phi}L$ gives

$$
J_{0\to1}=-\frac{2}{\hbar}\mathop{\mathrm{Im}}\langle L\rangle
=\left.\frac{1}{\hbar}\frac{\partial F}{\partial\phi}\right|_{\phi=0}.
$$

## Selected values

The ground state has four electrons and is even under spin interchange.
The lowest excitation has three electrons and lies $`0.1008321843270\,E_\ast`$
above the ground state. The negative current flows from site 1 to site 0
on the impurity bond and returns through the bath.

| Quantity | Value |
|---|---:|
| Ground-state energy in $E_\ast$ | $-4.3126596201987$ |
| $E/E_\ast$ | $-4.1756107304913$ |
| $F/E_\ast$ | $-4.4805847349772$ |
| $S$ | $1.5248700224297$ |
| $C$ | $1.0366422580083$ |
| $(\langle n_0\rangle,\langle n_1\rangle)$ | $(0.8474375280198,0.7961050569175)$ |
| $(\langle D_0\rangle,\langle D_1\rangle)$ | $(0.1677147350705,0.1468770850728)$ |
| $(\langle S_0^x\rangle,\langle S_1^x\rangle)$ | $(0.0389610942939,0.0439091191035)$ |
| $\langle H_{\mathrm{int}}\rangle/E_\ast$ | $0.6207274216936$ |
| $\hbar J_{0\to1}/E_\ast$ | $-0.0332685707760$ |

At the first positive fermionic frequency, $z=i\pi/\beta$:

| $ij$ | $E_\ast G_{ij}(z)$ | $\Sigma_{ij}(z)/E_\ast$ |
|---|---:|---:|
| 00 | $-0.020274976307-0.311754434149i$ | $0.933882700754-0.011955649301i$ |
| 01 | $0.133449201185+0.078526173540i$ | $-0.035972343505-0.030155460461i$ |
| 10 | $0.109924599870-0.114665661661i$ | $-0.037650711883+0.028663383909i$ |
| 02 | $0.029135133304+0.094328404611i$ | $-0.035139703585-0.001154223426i$ |
| 03 | $-0.017897902432+0.141233646845i$ | $0.033080789307-0.183991126607i$ |

## Spectral representation

The [reference calculation](../../packe/soc.py) rotates both impurity and bath to
the spin-$`x`$ basis, $d_{m,\pm}=(d_{m\uparrow}\pm d_{m\downarrow})/\sqrt{2}$,
and likewise for $b$. The hopping amplitudes in $L$ become $-t-2i\alpha$
and $-t$. With $N_d=N^d_\uparrow+N^d_\downarrow$ and
$X=N^d_\uparrow-N^d_\downarrow$,

$$
H_{\mathrm{int}}=\frac{U_\parallel}{2}N_d(N_d-1)
+\frac{U-U_\parallel}{4}(N_d^2-X^2).
$$

Each site's contribution to $X$ interchanges $+$ and $-$ on a singly
occupied site. Thus $X^2$ can change the total number $N_-$ of minus
electrons by two. The conserved labels are the total electron number $N$
and spin-interchange parity $P=(-1)^{N_-}$, both including the bath.
The largest block has dimension 38.

For eigenstates $a,b$ with $N_b=N_a+1$, write $p_a=e^{-\beta e_a}/Z$,
$x_{ab}=e_b-e_a$ and $s=P_aP_b=\pm1$. Only channel $s$ contributes.
The two-component vector $v_m^{ab}=\langle a|d_{m,s}|b\rangle$ determines
both the stored orbital residue $W^{ab}$ and the full spin-$`z`$ residue $R^{ab}$:

```math
W^{ab}=(p_a+p_b)v^{ab}(v^{ab})^\dagger,\qquad
R^{ab}=\frac12\begin{pmatrix}W^{ab}&sW^{ab}\\sW^{ab}&W^{ab}\end{pmatrix}.
```

All 11,440 pairs are retained, 5,720 in each channel. Each residue is
Hermitian, positive semidefinite and of rank one. The smallest diagonal
entry of $W^{ab}$ is $8.15\times10^{-31}$. For the 104 transitions with
$s=-1$ and $(N_a,P_a)=(0,+1),(1,-1),(6,+1),(7,-1)$ the off-diagonal
entries are real. A single minus electron or hole has a real Hamiltonian.
In the two-particle even sector the real minus-pair block couples to the
plus-pair block through a single impurity pair transfer, so its amplitudes
share a common phase. The same argument holds for holes. The solver checks
the vanishing imaginary parts before setting them to zero.

Define $G_{ij}(\tau)=-\langle T_\tau d_i(\tau)d_j^\dagger(0)\rangle$ and
$`G(i\omega_n)=\int_0^\beta e^{i\omega_n\tau}G(\tau)\,d\tau`$.
Without broadening or a residue cutoff,

$$
A(\omega)=\sum_{ab}R^{ab}\delta(\omega-x_{ab}),\qquad
G(z)=\sum_{ab}\frac{R^{ab}}{z-x_{ab}},\qquad
\rho=\sum_{ab}\frac{R^{ab}}{e^{\beta x_{ab}}+1}.
$$

## Matrix self-energy

The reference uses Dyson's equation. Define the composite fermion
$q_i=[d_i,H_{\mathrm{int}}]$ and the mixed correlator
$\mathcal F_{ij}(\tau)=-\langle T_\tau q_i(\tau)d_j^\dagger(0)\rangle$.
The equation of motion for $G$ gives a second route to the self-energy:

$$
\begin{aligned}
\Delta(z)&=V^2(z\mathbf 1_4-h_b)^{-1},\\
\Sigma(z)&=z\mathbf 1_4-h_d-\Delta(z)-G(z)^{-1},\\
\mathcal F(z)&=\Sigma(z)G(z),\qquad
\Sigma(z)=\mathcal F(z)G(z)^{-1}.
\end{aligned}
$$

The reference stores the product $\Sigma G$. Independent ED and NRG
Ljubljana evaluate $\mathcal F$ directly. Multiplying by $G^{-1}$ on
the **left** instead gives a maximum error of $`0.0913\,E_\ast`$ over
the positive frequencies. For $G$, $\Delta$ and $\Sigma$, reflection
from $i\omega$ to $-i\omega$ takes the Hermitian adjoint. For the mixed
correlator $\mathcal F(-i\omega)^\dagger=G(i\omega)\Sigma(i\omega)$.
See [Bulla, Hewson and Pruschke](https://doi.org/10.1088/0953-8984/10/37/021)
for the correlator ratio and [Kugler](https://doi.org/10.1103/PhysRevB.105.245132)
for the equations of motion and self-energy moments.

Let $M_k=\sum_{ab}x_{ab}^k R^{ab}$, so $M_0=\mathbf 1_4$. The expansion
$\Sigma(z)=\Sigma_\infty+\Sigma_1/z+O(z^{-2})$ has coefficients

```math
\begin{aligned}
\Sigma_\infty &= M_1-h_d = \langle\{q,d^\dagger\}\rangle,
\\ \Sigma_1 &= M_2-M_1^2-V^2\mathbf 1_4
          = \langle\{q,q^\dagger\}\rangle-\Sigma_\infty^2 .
\end{aligned}
```

The matrix anticommutators have entries $`\{q_i,d_j^\dagger\}`$ and
$`\{q_i,q_j^\dagger\}`$. With $U_{ii}=0$ and $U_{ij}$ the pair cost for
$i\ne j$, the static term includes exchange:
$`(\Sigma_\infty)_{ij}=\delta_{ij}\sum_k U_{ik}\rho_{kk}-U_{ij}\rho_{ij}`$.

## Reading the data

The grid is $z=i\omega_n$, $\omega_n=(2n+1)\pi/\beta$, $n=-50,\ldots,49$.
All $4\times4$ matrices use the original spin-$`z`$ order. Energies,
frequencies, $\Delta$, $\Sigma$ and $\Sigma_\infty$ are in $E_\ast$,
$G$ in $E_\ast^{-1}$, $\Sigma_1$ in $E_\ast^2$ and the current in $E_\ast/\hbar$.
The remaining quantities, including $\mathcal F$ and $W^{ab}$, are dimensionless.

| HDF5 path | Shape | Contents |
|---|---:|---|
| `levels/energy`, `levels/N`, `levels/parity` | 256 | $e_a,N_a,P_a$ sorted by $N$, then $P=+1,-1$, then energy |
| `thermo/E`, `thermo/F`, `thermo/S`, `thermo/C` | scalar | Full-system thermodynamics |
| `local/n`, `local/double`, `local/Sx` | 2 | $\langle n_m\rangle,\langle D_m\rangle,\langle S_m^x\rangle$ in site order |
| `local/rho` | 4 × 4 | One-body density matrix in the spin-$`z`$ basis |
| `local/interaction`, `local/particle_current` | scalar | $\langle H_{\mathrm{int}}\rangle,J_{0\to1}$ |
| `spectral/states` | 11440 × 2 | Zero-based indices $(a,b)$ into `levels/energy`, ordered by channel ($+$ first), then $a,b$ |
| `spectral/channel`, `spectral/omega` | 11440 | $s$ and $x_{ab}$ |
| `spectral/weight` | 11440 × 2 × 2 | Complex orbital residues $W^{ab}$ in channel $s$ |
| `green/index`, `green/omega` | 100 | Integer $n$ and real $\omega_n$ |
| `green/Delta`, `green/matrix` | 100 × 4 × 4 | $\Delta(i\omega_n),G(i\omega_n)$ |
| `self_energy/matrix`, `self_energy/mixed` | 100 × 4 × 4 | $\Sigma(i\omega_n),\mathcal F(i\omega_n)$ |
| `self_energy/static`, `self_energy/moment` | 4 × 4 | $\Sigma_\infty,\Sigma_1$ |

## Numerical accuracy and cross-checks

All 25 datasets agreed at 40 and 80 decimal digits to within
$2.30\times10^{-39}$ before rounding and gave identical binary64 components.
Verification requires an absolute change below $10^{-30}$ and, for every
element of `spectral/weight`, a relative change below $10^{-30}$ as well.
Each dataset stores `unit`, `precision_change` and `estimated_abs_error`.
The estimate is one binary64 spacing at the largest magnitude plus $10^{-30}$
(zero for integer labels). It is $5.55\times10^{-17}/E_\ast$ for $G$ and
$`1.11\times10^{-16}\,E_\ast`$ for $\Sigma$. The residues also have an
`estimated_rel_error` of $1.11\times10^{-16}$. These estimates concern
numerical evaluation of this finite model.

The [recorded comparisons](validation.json) give maximum absolute errors
over all 16 matrix elements:

| Calculation | Frequencies | $E_\ast G$ | $\mathcal F$ | $\Sigma/E_\ast$ |
|---|---:|---:|---:|---:|
| Spin-$`z`$ ED | 100 | $2.52\times10^{-15}$ | $1.10\times10^{-15}$ | $1.32\times10^{-14}$ |
| NRG Ljubljana 2026.12 | 50 positive | $5.89\times10^{-15}$ | $1.75\times10^{-15}$ | $2.18\times10^{-14}$ |
| TRIQS AtomDiag archive | 100 | $2.53\times10^{-14}$ | — | — |
| TRIQS PyED archive | 100 | $8.99\times10^{-16}$ | — | — |

**Independent ED.** The binary64 calculation builds all eight fermions
by tensor products in the spin-$`z`$ basis. It diagonalizes the full matrix,
then identifies $N$ and $P$ for each nondegenerate level. It checks every
dataset, using the anticommutators for the two self-energy moments and the
current on the $b_1\to b_0$ bond for $J_{0\to1}$. The [tests](../../tests/test_soc.py)
also differentiate the free energy with respect to the bond phase, reconstruct
the Matsubara matrices from the residues, check causality and recover the
noninteracting resolvent and isolated density-interaction limit.

**NRG Ljubljana.** The [native calculation](../../packe/nrg.py) uses complex
arithmetic and only total charge (`U1`). For each spin $\sigma$ set

$$
\xi=\sqrt{V^2+t_b^2},\qquad f_{0\sigma}=\frac{Vd_{1\sigma}-t_b b_{0\sigma}}{\xi},\qquad
a_\sigma=\frac{t_b d_{1\sigma}+Vb_{0\sigma}}{\xi},\qquad f_{1\sigma}=b_{1\sigma}.
$$

The seed contains $d_{0\sigma},a_\sigma,f_{0\sigma}$ for both spins and
the full interaction. One iteration adds $f_{1\sigma}$ with hopping $\xi$
to $f_{0\sigma}$ and onsite energy $E_1$.
The [matrix-chain convention](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/docs/docs/matrix-wilson-chains.md#coefficients-and-file-syntax)
preserves the vacuum energy. The calculation retains all 256 states in
nine charge sectors. The largest energy discrepancy was
$`1.87\times10^{-14}\,E_\ast`$. Full-density-matrix measurements check
all thermodynamic and local observables, including both Hermitian parts of
the off-diagonal densities. The two sets of 16 Matsubara correlators use
creation operators $d_i^\dagger$ and $q_i^\dagger=[H_{\mathrm{int}},d_i^\dagger]$
in the first slot, which the solver conjugates.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify soc-001
python -m packe generate soc-001 --output runs/soc-001.h5
python -m packe verify soc-001 --reference runs/soc-001.h5
```

For the native calculation install the [build prerequisites](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/README.md#requirements).
The `U1` solver requires `SYM_ALL=ON`. Use the pinned checkout below or
reuse it from [kondo-001](../kondo-001/#reproduction).

```sh
git clone https://github.com/rokzitko/nrgljubljana.git runs/nrgljubljana
git -C runs/nrgljubljana checkout --detach 498278e2185dcaab8cfe569d5ba7cc3093949693
cmake -S runs/nrgljubljana -B runs/build-all -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PWD/runs/prefix" -DSYM_MORE=ON -DSYM_ALL=ON \
  -DNRGLJUBLJANA_ENABLE_MATHEMATICA=OFF -DBuild_Tests=OFF
cmake --build runs/build-all --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build-all/nrginit++:$PWD/runs/build-all/c++:$PATH"
python -m packe verify soc-001 --nrg --triqs --report runs/soc-001-check.json
```

The flags work independently. Native inputs, logs and outputs are kept
in `runs/soc-001/nrg-*/`. The [TRIQS check](../../packe/triqs.py) caches
the two archives in `runs/soc-001/triqs/<commit>/`, verifies their SHA-256
digests and checks the mesh and both index lists of the single `G/bl` block.

## Comparing another solver

Supply all 100 frequencies or all 50 positive frequencies in increasing
order. Start each row with the real $\omega_n$, then give $G$, optionally
$\Sigma$, then optionally $\mathcal F$. Each matrix consists of 16 real/imaginary
pairs in row-major order in the specified spin-$`z`$ basis. The complete rows
have 33, 65 or 97 columns:

```text
# omega_n  ReG00 ImG00 ReG01 ImG01 ... ReG33 ImG33  [ReSigma00 ImSigma00 ... ReSigma33 ImSigma33  [ReF00 ImF00 ... ReF33 ImF33]]
```

```sh
python -m packe compare soc-001 matrix.dat --atol 1e-10
```

The absolute grid tolerance is $10^{-13}$. The solver tolerance (default
$10^{-12}$) applies to the complex modulus of each element's error in the
units above.
