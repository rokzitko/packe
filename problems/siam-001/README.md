# siam-001 · Anderson impurity with two discrete bath levels

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

This is the [TRIQS discrete-bath SIAM](https://github.com/TRIQS/benchmarks/blob/e51cbe48ac0e7106c5b9e0b1b80e17af58e4548f/SIAM_Discrete_Bath/model.py)
in a local magnetic field. The asymmetric bath and nonzero spin splitting make
the problem sensitive to chemical-potential shifts, field conventions and spin
ordering. Its six spin orbitals fit in a 64-dimensional Fock space. The bath
consists of exactly two levels; there is no continuum extrapolation.

## Hamiltonian and ensemble

Let $d_\sigma$ annihilate an impurity electron and $b_{j\sigma}$ a bath electron,
with $j=0,1$ and $\sigma=\uparrow,\downarrow$. Write $n_\sigma=d^\dagger_\sigma d_\sigma$
and $n_d=n_\uparrow+n_\downarrow$. In units of $E_\ast$ the grand-canonical
generator is

$$
\begin{aligned}
K={}&\epsilon_d n_d + U n_\uparrow n_\downarrow - h(n_\uparrow-n_\downarrow)\\
 &+\sum_{j,\sigma} E_j b^\dagger_{j\sigma} b_{j\sigma}
 +\sum_{j,\sigma} V_j (d^\dagger_\sigma b_{j\sigma}+b^\dagger_{j\sigma} d_\sigma).
\end{aligned}
$$

| Parameter | Value |
|---|---:|
| $\epsilon_d/E_\ast$ | $-2$ |
| $U/E_\ast$ | $5$ |
| $h/E_\ast$ | $0.2$ |
| $(E_0,E_1)/E_\ast$ | $(0,4)$ |
| $(V_0,V_1)/E_\ast$ | $(2,5)$ |
| $\beta E_\ast$ | $5$ |

The decimal inputs are exact. Set $k_B=\hbar=1$ and use the empty state as the
energy zero. The TRIQS parameter `mu=2` is already included in $\epsilon_d$.
The bath energies are used as given. The field acts only on the impurity,
so $\epsilon_\uparrow=-2.2$ and $\epsilon_\downarrow=-1.8$. Per spin,
the hybridization function is $\Delta(z)=4/z+25/(z-4)$ in these units.

The trace includes all particle numbers with $Z=\mathrm{Tr}\exp(-\beta K)$.
The thermodynamic data refer to the **entire three-orbital system**:
$E=\langle K\rangle$, $F=-\ln Z/\beta$, $S=\beta(E-F)$ and
$C=\beta^2(\langle K^2\rangle-E^2)$. No host contribution has been subtracted.

## Selected values

The table rounds the stored values for display. The ground state lies in
$(N_\uparrow,N_\downarrow)=(1,1)$, where the numbers count all three orbitals.

| Quantity | Value |
|---|---:|
| Ground-state energy | $-8.84634320559094$ |
| $E$ | $-8.78526925546107$ |
| $F$ | $-8.86824341977799$ |
| $S$ | $0.414870821584610$ |
| $C$ | $0.828816051052290$ |
| $\langle n_\uparrow\rangle$ | $0.584961181790147$ |
| $\langle n_\downarrow\rangle$ | $0.556063261036053$ |
| $\langle n_d\rangle$ | $1.14102444282620$ |
| $\langle n_\uparrow n_\downarrow\rangle$ | $0.295382649599863$ |
| $G_\uparrow(i\pi/\beta)$ | $0.0582401185086952-0.0859311322902310i$ |
| $G_\downarrow(i\pi/\beta)$ | $0.0558368646125040-0.0912498246024991i$ |

## Spectral representation

For eigenstates of $K$ with energies $e_a$ and probabilities $p_a=e^{-\beta e_a}/Z$,
let $x_{ab}=e_b-e_a$ and
$w_{ab,\sigma}=(p_a+p_b)\lvert\langle b|d^\dagger_\sigma|a\rangle\rvert^2$.
The per-spin functions are

$$
A_\sigma(\omega)=\sum_{a,b}w_{ab,\sigma}\delta(\omega-x_{ab}),\qquad
G_\sigma(z)=\sum_{a,b}\frac{w_{ab,\sigma}}{z-x_{ab}}.
$$

The retarded convention is $`A_\sigma=-\mathrm{Im}\,G_\sigma(\omega+i0^+)/\pi`$.
The Matsubara arguments are $z=i\omega_n$ with
$\omega_n=(2n+1)\pi/\beta$, $n=-50,\ldots,49$.

The [diagonalization](../../packe/siam.py) uses the bit order
$(d_\uparrow,d_\downarrow,b_{0\uparrow},b_{0\downarrow},b_{1\uparrow},b_{1\downarrow})$
from least to most significant bit. Each spin has 300 candidate transitions
between adjacent number sectors. Six vanish by a selection rule: when the
opposite spin is absent or fills all three orbitals, the active spin is
quadratic. Adding a particle to a one-particle eigenstate cannot produce a
pair lacking the initially occupied mode. The calculation checks these zeros
explicitly and retains the other 294 transitions per spin, with **no weight
cutoff or broadening**. Equal transition energies may occur more than once.

## Reading the data

All paths below are relative to the HDF5 root. Energies and frequencies have
units of $E_\ast$, Green functions of $E_\ast^{-1}$ and all other data are
dimensionless. `spin` denotes `up` or `down`.

| Path | Shape | Contents |
|---|---:|---|
| `levels/N_up`, `levels/N_down`, `levels/energy` | 64 each | Ordered by increasing $N_\uparrow$, then $N_\downarrow$, then energy |
| `thermo/E`, `thermo/F`, `thermo/S`, `thermo/C` | scalar | Full-system grand-canonical quantities |
| `local/n_up`, `local/n_down`, `local/n_d`, `local/double` | scalar | Spin occupations, total impurity occupation and double occupancy |
| `spectral/spin/omega`, `spectral/spin/weight` | 294 each | Paired transition energies and integrated weights, in sector and state order |
| `green/index`, `green/omega` | 100 each | Integer $n$ and real $\omega_n$ in increasing order |
| `green/up`, `green/down` | 100 each | Complex $G_\sigma(i\omega_n)$ |

For example, reconstruct the first positive-frequency value from the spectrum
from the repository root:

```python
import h5py
import numpy as np

with h5py.File("problems/siam-001/reference.h5", "r") as f:
    x = f["spectral/up/omega"][:]
    w = f["spectral/up/weight"][:]
    z = 1j * f["green/omega"][50]
    print(np.sum(w / (z - x)), f["green/up"][50])
```

## Accuracy assessment

`mpmath.eigsy` diagonalizes every $(N_\uparrow,N_\downarrow)$ block at 40 and
80 decimal digits. The largest block has dimension nine. Both calculations
must agree to $10^{-30}$ in absolute value before rounding and give identical
binary64 results for each real and imaginary component after rounding.
For this revision the largest pre-rounding change was $1.39\times10^{-39}$ or less.

Each dataset stores `unit`, `precision_change` (maximum absolute change) and
`estimated_abs_error`. For numerical data the last is one binary64 spacing at
the largest magnitude in the dataset plus $10^{-30}$ for the precision check.
For integer labels it is zero. For example, each complex Green-function array
has an estimated maximum absolute error of $2.78\times10^{-17}$ in the stated units.
These are numerical estimates for the specified finite model, not confidence
intervals or rigorous bounds on implementation error. The root attributes
record the inputs, solver source digest, working precisions and software versions.

With $\bar\sigma$ the opposite spin, the checks on the unbroadened moments
$M_{k\sigma}=\sum_{a,b}w_{ab,\sigma}x_{ab}^k$ are

$$
\begin{aligned}
M_{0\sigma}&=1,\\
M_{1\sigma}&=\epsilon_\sigma+U\langle n_{\bar\sigma}\rangle,\\
M_{2\sigma}&=\epsilon_\sigma^2+U(2\epsilon_\sigma+U)\langle n_{\bar\sigma}\rangle
             +\sum_j V_j^2.
\end{aligned}
$$

## Cross-checks

Run `python -m packe verify siam-001 --nrg --triqs` from the repository root.
The table gives maximum absolute differences from the uncut reference across
both spins in the [recorded run](validation.json).

| Calculation | Frequencies per spin | Maximum error in $G$ |
|---|---:|---:|
| NRG Ljubljana 2026.12, direct FDM | 50 positive | $2.51\times10^{-16}$ |
| TRIQS AtomDiag archive | 100 | $3.55\times10^{-16}$ |
| TRIQS PyED archive | 100 | $5.69\times10^{-16}$ |
| Pomerol archive | 100 | $8.10\times10^{-9}$ |

**NRG Ljubljana.** The [native calculation](../../packe/nrg.py) rotates the
bath to $f_0=(2b_0+5b_1)/\sqrt{29}$ and $f_1=(-5b_0+2b_1)/\sqrt{29}$
for each spin. The impurity hopping is $\sqrt{29}$, the onsite energies are
$(100/29,16/29)$ and the chain hopping is $40/29$. Manual chain inputs use
`theta=29π` and `Gamma=-1`. `MAGFIELDEPS` uses $+BS_z$ with $B=-2h=-0.4$.
The centered bath terms $\zeta_j(n_j-1)$ require adding $4$ to NRG energies,
$E$ and $F$ to recover the energy zero above.

The `QSZ` seed contains the impurity and $f_0$; one iteration adds $f_1$.
All 64 states must be retained in the correct sectors. The largest energy
discrepancy was $1.78\times10^{-14}$. The comparison also checks every thermal
and local scalar. The absolute acceptance tolerance is $10^{-12}$ for solver
values and $10^{-13}$ for temperature and Matsubara grids.

**TRIQS archives.** AtomDiag and PyED must agree with the full reference.
The [Pomerol archive](https://github.com/TRIQS/benchmarks/commit/3cff33c0f7cca63c576404982e7238e404cb2523)
is a diagnostic for small-residue truncation. The
[contemporaneous Pomerol implementation](https://github.com/pomerol-ed/pomerol/blob/fd312b2bc1918e0fd2f463315efe01a84a4a25ef/src/pomerol/GreensFunctionPart.cpp#L29-L69)
retains individual terms with $w_{ab,\sigma}\gt 10^{-8}$ before combining poles.
Applying this rule to the stored transitions leaves 47 per spin, removes
$2.26\times10^{-8}$ and $2.76\times10^{-8}$ of the up and down weights,
respectively, and reproduces the archive within $3.60\times10^{-16}$.
The verifier reports the full discrepancy and separately requires agreement
with this diagnostic sum at the same solver tolerance. The archive does not
identify the exact solver build.
