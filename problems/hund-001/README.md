# hund-001 · A Kanamori dimer with a shared bath

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

In the [TRIQS Dimer benchmark](https://github.com/TRIQS/benchmarks/blob/e51cbe48ac0e7106c5b9e0b1b80e17af58e4548f/Dimer/model.py),
two interacting orbitals couple to the same two bath levels. Only the even
orbital combination hybridizes directly. The unequal impurity energies mix
the even and odd combinations, and the Green function has large off-diagonal
elements in the original orbital basis. The local interaction includes both
spin exchange and pair hopping.

## Hamiltonian and ensemble

Let $d_{m\sigma}$ and $b_{j\sigma}$ annihilate impurity and bath electrons,
respectively, with $m,j=0,1$ and $\sigma=\uparrow,\downarrow$. Define
$n_{m\sigma}=d^\dagger_{m\sigma}d_{m\sigma}$, $n_m=\sum_\sigma n_{m\sigma}$,
$D_m=n_{m\uparrow}n_{m\downarrow}$, $P_m=d_{m\downarrow}d_{m\uparrow}$ and
$\mathbf S_m$ as the spin of orbital $m$ in units of $\hbar$. Write

$$
B=\sum_\sigma(d^\dagger_{0\sigma}d_{1\sigma}+\mathrm{H.c.}),\qquad
Q=P_0^\dagger P_1+P_1^\dagger P_0.
$$

The grand-canonical generator is $K=K_d+K_{\mathrm{int}}+K_b+K_{\mathrm{hyb}}$ with

```math
\begin{aligned}
K_d &= \epsilon_0 n_0+\epsilon_1 n_1-tB,
\\ K_{\mathrm{int}} &= U(D_0+D_1)+(U-5J/2)n_0n_1-2J\,\mathbf S_0\cdot\mathbf S_1+JQ,
\\ K_b &= \sum_{j\sigma} E_j b^\dagger_{j\sigma}b_{j\sigma},
\\ K_{\mathrm{hyb}} &= \sum_{mj\sigma} V_j(d^\dagger_{m\sigma}b_{j\sigma}+\mathrm{H.c.}).
\end{aligned}
```

The interorbital density couplings are $U-3J$ for parallel spins and $U-2J$
for antiparallel spins. The coefficient of $S_0^+S_1^-+\mathrm{H.c.}$ is
$-J$, whereas the coefficient of $Q$ is $+J$. These are the
[density couplings](https://github.com/TRIQS/triqs/blob/9bd8c2bfdb1c4293f5d6265fe24a461593dd2f1f/python/triqs/operators/util/U_matrix.py#L135-L169)
and [operator signs](https://github.com/TRIQS/triqs/blob/9bd8c2bfdb1c4293f5d6265fe24a461593dd2f1f/python/triqs/operators/util/hamiltonians.py#L89-L187)
of the TRIQS version recorded in the AtomDiag archive.

| Parameter | Exact value |
|---|---:|
| $(\epsilon_0,\epsilon_1)/E_\ast$ | $(0,0.1)$ |
| $(t,U,J)/E_\ast$ | $(0.2,1,0.2)$ |
| $(E_0,E_1)/E_\ast$ | $(0.27,-0.4)$ |
| $(V_0,V_1)/E_\ast$ | $(1,1)$ |
| $\beta E_\ast$ | $5$ |

Set $k_B=\hbar=1$. The chemical potential and field are zero. The empty
state has energy zero. Both rows of the impurity–bath hopping matrix are
$(V_0,V_1)$, so every element of the hybridization matrix is

$$
\Delta_{mn}(z)=\frac{V_0^2}{z-E_0}+\frac{V_1^2}{z-E_1}.
$$

The sign of the hopping $-t$ is specified relative to these real, positive
couplings. The two levels form the entire bath. With $`Z=\mathrm{Tr}\,e^{-\beta K}`$,
the trace runs over all 256 states of the four orbitals. The stored quantities
$E=\langle K\rangle$, $F=-\ln Z/\beta$, $S=\beta(E-F)$ and
$C=\beta^2(\langle K^2\rangle-E^2)$ include the bath.

## Selected values

The ground state is a four-electron singlet. The first excitation is a
three-electron doublet at $`0.0548849881184\,E_\ast`$ above it. At the specified
temperature the two impurity spins are negatively correlated despite the
ferromagnetic Hund exchange.

| Quantity | Value |
|---|---:|
| Ground-state energy | $-4.1706782332554$ |
| $E$ | $-4.0792944794264$ |
| $F$ | $-4.4100192705359$ |
| $S$ | $1.6536239555473$ |
| $C$ | $0.7437009932598$ |
| $\langle n_0\rangle$ | $0.5031166740623$ |
| $\langle n_1\rangle$ | $0.4647818702560$ |
| $\langle D_0\rangle$ | $0.0538188941216$ |
| $\langle D_1\rangle$ | $0.0457533625417$ |
| $\langle n_0 n_1\rangle$ | $0.1407592420918$ |
| $\langle\mathbf S_0\cdot\mathbf S_1\rangle$ | $-0.0657605797904$ |
| $\langle(\mathbf S_0+\mathbf S_1)^2\rangle$ | $0.4450443636630$ |
| $\langle B\rangle$ | $0.8372678262124$ |
| $\langle Q\rangle$ | $0.0759825769089$ |

In orbital order $(0,1)$, the first positive Matsubara value for **either spin** is

$$
E_\ast G_\sigma(i\pi/\beta)=
\begin{pmatrix}
-0.393993082008-0.454347746038i & 0.380303247795+0.270004285387i\\
 0.380303247795+0.270004285387i & -0.405261727359-0.439230329506i
\end{pmatrix}.
$$

## Matrix spectral representation

Define $G_{mn,\sigma}(\tau)=-\langle T_\tau d_{m\sigma}(\tau)d^\dagger_{n\sigma}(0)\rangle$.
For eigenstates $a,b$ with energies $e_a,e_b$ and probabilities
$p_a=e^{-\beta e_a}/Z$, set $x_{ab}=e_b-e_a$ and
$v_m^{ab}=\langle a|d_{m\sigma}|b\rangle$. Suppressing the spin index,

$$
W^{ab}_{mn}=(p_a+p_b)v_m^{ab}(v_n^{ab})^*,\qquad
A(\omega)=\sum_{ab}W^{ab}\delta(\omega-x_{ab}),\qquad
G(z)=\sum_{ab}\frac{W^{ab}}{z-x_{ab}}.
$$

Each real symmetric residue is positive semidefinite and of rank one.
Its off-diagonal elements can have either sign. Equal poles remain separate;
there is no broadening or residue cutoff. The Matsubara grid is
$z=i\omega_n$, $\omega_n=(2n+1)\pi/\beta$, $n=-50,\ldots,49$.

The [calculation](../../packe/hund.py) works in the original star basis.
From the least significant bit the orbital order is $d_0,d_1,b_0,b_1$,
with up before down on each orbital. Within every $(N_\uparrow,N_\downarrow)$
sector, the solver diagonalizes total spin squared, including the bath, and then $K$
at fixed total spin. The largest Hamiltonian block has dimension 20.
Of 3920 state pairs per spin with the correct particle numbers, 320 violate
$\lvert S_{\mathrm{tot}}^{b}-S_{\mathrm{tot}}^{a}\rvert=1/2$. Both matrix elements
must vanish to $10^{-30}$ for every such pair. The other 3600 transitions
per spin are retained, including diagonal weights as small as $9.84\times10^{-28}$.

## Reading the data

Energies and frequencies are in units of $E_\ast$, Green functions in
$E_\ast^{-1}$ and all other data are dimensionless. Replace `spin` in each
path with `up` or `down`. The last two matrix indices are the impurity orbitals.

| HDF5 path | Shape | Contents |
|---|---:|---|
| `levels/energy`, `levels/N_up`, `levels/N_down`, `levels/two_S` | 256 | Energies, electron counts by spin and $2S_{\mathrm{tot}}$, sorted by $N_\uparrow,N_\downarrow$, then energy |
| `thermo/E`, `thermo/F`, `thermo/S`, `thermo/C` | scalar | Full-system thermodynamics |
| `local/n_0`, `local/n_1`, `local/double_0`, `local/double_1` | scalar | $\langle n_m\rangle$ and $\langle D_m\rangle$ |
| `local/density`, `local/spin_dot`, `local/spin2` | scalar | $\langle n_0n_1\rangle$, $\langle\mathbf S_0\cdot\mathbf S_1\rangle$, $\langle(\mathbf S_0+\mathbf S_1)^2\rangle$ |
| `local/hop`, `local/pair_hop` | scalar | $\langle B\rangle$ and $\langle Q\rangle$ |
| `spectral/spin/states` | 3600 × 2 | Zero-based indices $(a,b)$ into `levels/energy` |
| `spectral/spin/omega`, `spectral/spin/weight` | 3600, 3600 × 2 × 2 | Poles $x_{ab}$ and integrated residues $W^{ab}$ |
| `green/index`, `green/omega` | 100 | Integer $n$ and real $\omega_n$ |
| `green/spin` | 100 × 2 × 2 | Complex orbital matrix $G_\sigma(i\omega_n)$ |

## Numerical accuracy

All 27 datasets are evaluated at 40 and 80 decimal digits. The maximum
absolute change before rounding was below $1.06\times10^{-39}$. Verification
requires agreement to $10^{-30}$ and identical binary64 components. Each
dataset records its `unit`, `precision_change` and `estimated_abs_error`.
The estimate is one binary64 spacing at the largest magnitude in the dataset
plus $10^{-30}$, or zero for integer labels. For each Green-function array
it is $1.11\times10^{-16}/E_\ast$. These are numerical estimates for the
finite Hamiltonian.

The solver checks the zeroth and first matrix moments before rounding.
For these parameters $U=5J$, so the interaction contribution to the first
moment is proportional to the identity:

```math
\sum_{ab}W^{ab}=\mathbf 1,\qquad
\sum_{ab}x_{ab}W^{ab}=
\begin{pmatrix}\epsilon_0&-t\\-t&\epsilon_1\end{pmatrix}
+\frac{U}{2}\langle n_0+n_1\rangle\mathbf 1.
```

The [tests](../../tests/test_hund.py) also check the Fermi-weighted sums.
With $f(x)=1/(e^{\beta x}+1)$, $\sum_{ab}f(x_{ab})W^{ab}$ has diagonal entries
$\langle n_m\rangle/2$ and off-diagonal entries $\langle B\rangle/4$.
The occupied first moment, traced over orbitals and summed over spins,
gives $\langle K_d+2K_{\mathrm{int}}+K_{\mathrm{hyb}}/2\rangle$. Further checks recover
the free four-orbital resolvent and the isolated Kanamori atom: for zero
orbital energies and $t=0$ its two-electron triplet lies at $U-3J$ and its
three singlets at $U-J,U-J,U+J$.

## Cross-checks

The [recorded comparisons](validation.json) give these maximum absolute
differences over all four orbital components and both spins:

| Calculation | Frequencies per spin | Maximum error in $E_\ast G$ |
|---|---:|---:|
| NRG Ljubljana 2026.12, direct FDM | 50 positive | $3.35\times10^{-15}$ |
| TRIQS AtomDiag archive | 100 | $7.02\times10^{-15}$ |
| TRIQS PyED archive | 100 | $1.59\times10^{-15}$ |
| Pomerol archive | 100 | $2.25\times10^{-7}$ |

**NRG Ljubljana.** The [native calculation](../../packe/nrg.py) uses
$f_0=(b_0+b_1)/\sqrt{2}$ and $f_1=(b_0-b_1)/\sqrt{2}$ per spin. In the
chosen units both impurity orbitals hop to $f_0$ with amplitude $\sqrt{2}$.
The two chain energies are $-0.065$ and the hopping is $0.335$. The centered
chain terms $\zeta_j(n_{f_j}-1)$ require adding $E_0+E_1=-0.13$ to the reported
energies, $E$ and $F$. The `QSZ` seed contains both interacting orbitals and
$f_0$. One iteration adds $f_1$ and retains all 256 states. The maximum
level discrepancy was $`1.33\times10^{-14}\,E_\ast`$. The full-density-matrix
check includes every local observable and all four thermodynamic quantities.

**TRIQS archives.** AtomDiag and PyED must match the uncut reference.
The [Pomerol data](https://github.com/TRIQS/benchmarks/commit/3cff33c0f7cca63c576404982e7238e404cb2523)
are a separate diagnostic. The [historical implementation](https://github.com/pomerol-ed/pomerol/blob/fd312b2bc1918e0fd2f463315efe01a84a4a25ef/src/pomerol/GreensFunctionPart.cpp#L29-L69)
retains $`\lvert W^{ab}_{mn}\rvert\gt 10^{-8}`$ **per element**, before combining
equal poles. This leaves 596, 598, 598 and 599 terms in elements 00, 01, 10
and 11, respectively, for each spin. It removes $1.14\times10^{-6}$ and
$1.08\times10^{-6}$ of the two diagonal weights and reproduces the archive
within $1.52\times10^{-15}/E_\ast$. The archive does not identify the solver
build. The [verifier](../../packe/triqs.py) reports the full discrepancy
and requires agreement with the cutoff calculation separately.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify hund-001
python -m packe generate hund-001 --output runs/hund-001.h5
python -m packe verify hund-001 --reference runs/hund-001.h5
```

For NRG Ljubljana follow the [pinned source and CMake instructions](../kondo-001/#reproduction)
through the configure step, then run:

```sh
cmake --build runs/build --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build/nrginit++:$PWD/runs/build/c++:$PATH"
python -m packe verify hund-001 --nrg --triqs --report runs/hund-001-check.json
```

The optional flags work independently. Native inputs, logs and outputs are
kept in `runs/hund-001/nrg-*/`. The three TRIQS archives are cached in
`runs/hund-001/triqs/<commit>/` and checked against the pinned SHA-256 digests.

## Comparing another solver

Use all 100 frequencies or all 50 positive ones in increasing order.
The first column is the real $\omega_n$. Each spin block gives the real
and imaginary parts of $G_{mn,\sigma}(i\omega_n)$ in row-major order:

```text
# omega_n  Re00_up Im00_up Re01_up Im01_up Re10_up Im10_up Re11_up Im11_up  Re00_dn Im00_dn Re01_dn Im01_dn Re10_dn Im10_dn Re11_dn Im11_dn
```

```sh
python -m packe compare hund-001 dimer.dat --atol 1e-10
```

The absolute grid tolerance is $10^{-13}$. The solver tolerance (default
$10^{-12}$) applies to the complex modulus of the error in each element.
