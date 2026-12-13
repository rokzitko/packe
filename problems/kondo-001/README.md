# kondo-001 · Overscreening in the two-channel Kondo model

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

Two equivalent conduction bands couple antiferromagnetically to a single
spin $1/2$. Either band alone could screen the spin. With equal exchange
the system instead approaches the overscreened fixed point, with a residual
impurity entropy of $\tfrac12\ln 2$ and a logarithmically divergent impurity
susceptibility. This entry follows the crossover at finite bandwidth.

## Physical problem

Use $k_B=\hbar=g\mu_B=1$, chemical potential zero and zero magnetic field.
For channels $a=1,2$ and spin projections $\sigma=\uparrow,\downarrow$,

```math
H=\sum_{ak\sigma}\epsilon_k c^\dagger_{ak\sigma}c_{ak\sigma}
  +J\,\mathbf S\cdot(\mathbf s_1+\mathbf s_2),\qquad
\mathbf s_a=\frac12\sum_{\sigma\sigma'} f^\dagger_{a\sigma}
  \boldsymbol{\sigma}_{\sigma\sigma'} f_{a\sigma'} .
```

Here $\mathbf S^2=3/4$, $\boldsymbol{\sigma}$ denotes the Pauli matrices
and $f_{a\sigma}=\sum_k u_k c_{ak\sigma}$ is a normalized local orbital.
The flat local density of states **per spin and per channel** is

$$
\rho(\omega)=\sum_k |u_k|^2\delta(\omega-\epsilon_k)
   =\frac{\Theta(D-|\omega|)}{2D}.
$$

The half-bandwidth is $D=1$. The bare isotropic exchange is $J/D=0.4$,
so $\rho(0)J=0.2$. There is no potential scattering or channel mixing.
Both band charges fluctuate in the grand-canonical ensemble.

Define the host by removing the spin and retaining both bands. The
observables are

$$
S_{\mathrm{imp}}=S_{\mathrm{full}}-S_{\mathrm{host}},\qquad
T\chi_{\mathrm{imp}}=\langle (S^z+S^z_{\mathrm{bands}})^2\rangle_{\mathrm{full}}
     -\langle (S^z_{\mathrm{bands}})^2\rangle_{\mathrm{host}}.
$$

$S^z_{\mathrm{bands}}$ sums the spin over both bands. The field defining this
**uniform** susceptibility couples to the impurity and conduction electrons
with the same $g$ factor. A local field would measure a different response.
At $J=0$ the two differences are exactly $\ln 2$ and $1/4$.

## Results

The reference grid is $T_j/D=10^{-j/2}$ for $j=1,\ldots,12$.
The [HDF5 file](reference.h5) includes pointwise estimates of the absolute
numerical errors $u$ on this grid. Selected values are:

| $T/D$ | $S_{\mathrm{imp}}$ | $u(S_{\mathrm{imp}})$ | $T\chi_{\mathrm{imp}}$ | $u(T\chi_{\mathrm{imp}})$ |
|---:|---:|---:|---:|---:|
| $10^{-0.5}$ | 0.62802 | 0.0025 | 0.14932 | 0.0015 |
| $10^{-1}$ | 0.62355 | 0.00077 | 0.12380 | 0.00032 |
| $10^{-2}$ | 0.55924 | 0.00058 | 0.07184 | 0.00027 |
| $10^{-3}$ | 0.43542 | 0.00063 | 0.02367 | 0.00017 |
| $10^{-4}$ | 0.36587 | 0.00020 | 0.004543 | 0.000057 |
| $10^{-5}$ | 0.349583 | 0.000054 | 0.000676 | 0.000025 |
| $10^{-6}$ | 0.346981 | 0.000032 | 0.000092 | 0.000022 |

On cooling from $T/D=10^{-4}$ through $10^{-5}$ to $10^{-6}$,
$D\chi_{\mathrm{imp}}$ increases by about 22 and 24 on successive decades.
This is consistent with the [logarithmic low-temperature response](https://doi.org/10.1016/0550-3213(91)90419-X).
In contrast, a free moment would give a tenfold increase in $\chi$ per decade.
The estimated relative uncertainty in $T\chi_{\mathrm{imp}}$ reaches 24%
at the lowest grid point, so these increments do not determine a precise
logarithmic coefficient.

For $K$ equivalent channels and impurity spin $S$ with $0\lt 2S\lt K$,
[Affleck and Ludwig](https://doi.org/10.1103/PhysRevLett.67.161) give the
boundary entropy

```math
S_{\mathrm{imp}}(0)=\ln\frac{\sin[(2S+1)\pi/(K+2)]}{\sin[\pi/(K+2)]}
              =\tfrac12\ln 2\quad(K=2,\;S=1/2).
```

The two colder NRG points test this prediction independently of the
finite-temperature reference grid:

| $T/D$ | Primary $S_{\mathrm{imp}}$ | Difference from $\tfrac12\ln 2$ |
|---:|---:|---:|
| $10^{-8}$ | 0.34657806 | $+4.47\times10^{-6}$ |
| $10^{-9}$ | 0.34657258 | $-1.01\times10^{-6}$ |

For each series and the exact-host check below, both entropies must be within
$10^{-4}$ of the limit and their absolute difference below $2\times10^{-5}$.
These are verification tolerances for the plateau. The two temperatures
are excluded from the reference grid: a small residual error in the
subtraction of spin variances is amplified by $1/T$ in $\chi_{\mathrm{imp}}$.

The small deviation from the exact entropy is not an error estimate. At
$T/D=10^{-9}$, replacing only the subtracted host by an untruncated free
trace shifts the primary entropy by about $-9.2\times10^{-6}$. The change
removes the cancellation of truncation errors between the two NRG traces.

## Numerical procedure

The [calculation](../../packe/continuum.py) uses the Hamiltonian of the
[NRG Ljubljana multichannel benchmark](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/test/scientific/SP2K_ENTROPY.md)
with [Z discretization](https://doi.org/10.1103/PhysRevB.79.085106) and eight
twists $z=i/8$, $i=1,\ldots,8$. The initializer uses `spin=1/2` and
`jz=jperp=0.4`. Both Wilson chains grow simultaneously. `SP2KSU2` exploits
$\mathrm{Sp}(4)$ and spin $\mathrm{SU}(2)$ symmetry. At fixed $z$ the full
and `--bath-only` runs have identical hoppings, temperatures and truncation
settings. Subtract their `td` entropy and total spin variance at each selected
shell, then average the differences over twists.

| Series | $k$ | $\Lambda=10^{1/k}$ | `keepenergy` | Target $\bar\beta$ | Last site |
|---|---:|---:|---:|---:|---:|
| `primary` | 2 | 3.16228 | 14 | 1.0 | 38 |
| `finer` | 3 | 2.15443 | 10 | 1.4 | 55 |
| `fewer` | 2 | 3.16228 | 13 | 1.0 | 38 |
| `earlier` | 2 | 3.16228 | 14 | 1.4 | 37 |

Here $k$ counts shells per half decade. The seed $N=0$ includes the first
orbital of each chain. For conventional shell thermodynamics, set

$$
c_\Lambda=(1-\Lambda^{-1})/\ln\Lambda,\qquad
T_N/D=c_\Lambda\Lambda^{(3-N)/2-z}/\bar\beta .
$$

Choose $b$ as the integer nearest to
$3-2z+2\log_\Lambda(c_\Lambda/\bar\beta_{\mathrm{target}})$, then use
$\bar\beta=c_\Lambda\Lambda^{(3-b)/2-z}$. This puts shell $N_j=kj+b$
at $T_j$ without interpolation. Twists $z$ and $z+1/2$ have equal
$\bar\beta$ and opposite shell parity. `earlier` uses one fewer site
per channel for four twists and the same shell for the other four.

`keepenergy` sets the excitation cutoff in shell units $T_N\bar\beta$.
Near-degenerate multiplets are protected with `safeguard=1e-8` and
`fixeps=1e-10`. The `keep=8000` ceiling must stay inactive. Full
diagonalization uses `dsyevd` for the impurity and `dsyev` for the highly
degenerate free bath.

## Uncertainty and independent checks

For each observable at each temperature let $X$ be the primary mean,
$X_r$ the mean for series $r$ and $P_i$ the mean at primary twists
$i/8$ and $(i+4)/8$, $i=1,\ldots,4$. We report

$$
u(X)=|X_{\mathrm{finer}}-X_{\mathrm{earlier}}|+|X_{\mathrm{earlier}}-X|
     +|X_{\mathrm{fewer}}-X|+\max_i |P_i-X|.
$$

The first term compares meshes at the same target $\bar\beta$. It includes
the effect of lowering the energy cutoff on the finer mesh. The other
terms probe shell selection, truncation and twist sampling. The estimate
has no statistical confidence level and does not bound biases common to all
series. The central values are at finite $\Lambda$, without extrapolation.

The [independent calculations](../../packe/thermo.py) check:

- **Exchange normalization.** Two free orbitals have five spin singlets,
  four doublets and one triplet. Coupling to the impurity gives energies
  $E/J=(-1,-3/4,0,1/4,1/2)$ with degeneracies $(2,4,10,12,4)$.
  Native collection checks these levels and total spins. Offline verification
  checks the thermal trace and directly diagonalizes all 512 states of the
  first extension in sectors of the two band charges and total $S_z$.
  The largest absolute deviation in either trace is $1.8\times10^{-15}$.
- **Bath mapping.** Reconstruct each Wilson chain by high-precision Lanczos
  iteration on the logarithmic star. The calculation uses 226 to 307 decimal
  digits, increasing precision with the expected loss of orthogonality
  along the chain. The largest relative discrepancy in the hoppings is
  $1.0\times10^{-15}$.
- **Host subtraction.** Diagonalize the free chain without many-body
  truncation. The even-to-odd hopping block has singular values $s_\ell$,
  giving levels $\pm s_\ell$ and an extra zero for odd length, each with
  two spins and two channels. This checks the NRG host at every sampled
  temperature; the subtracted host is the matched NRG calculation. Maximum
  absolute errors for the primary host are $9.69\times10^{-5}$ in entropy
  and $3.21\times10^{-6}$ in spin variance. The acceptance limits over
  all four series are $0.003$ and $0.00015$, respectively.

## Files

| HDF5 path | Contents |
|---|---|
| `thermo/T`, `thermo/S_imp`, `thermo/Tchi_imp` | Temperatures in units of $D$ and the two primary means |
| `uncertainty/<observable>` | Pointwise $u(X)$ for each mean |
| `convergence/<series>/<observable>` | Alternative means including `four_twists` at $z=1/4,1/2,3/4,1$ |
| `convergence/pair_spread/<observable>` | Largest deviation of a primary pair mean from $X$ |
| `diagnostics/T`, `diagnostics/<series>/S_imp` | Colder entropy checks, including `exact_host` with only the primary host trace replaced |
| `shells/<series>/KONDO`, `shells/<series>/CLEAN` | Original $(T/D,S,\langle S_z^2\rangle)$ columns indexed by twist and shell |
| `shells/<series>/xi` | Common hoppings for either channel, including the unused last coefficient |

Series attributes record the cutoffs, $\Lambda$, target and actual
$\bar\beta$, and shell selections for the grid and the plateau. In
`nrg_provenance`, `inputs_sha256` hashes each space-separated initializer
command followed by the hexadecimal SHA-256 digest of `param`, concatenated
in the series order above, increasing twist and `KONDO` before `CLEAN`.

## Reproduction

From the repository root with the [Python dependencies](../../README.md#reproduce-the-reference):

```sh
python -m packe verify kondo-001
```

For native replay use `instantiate` and `nrg` from the same NRG Ljubljana
build. The reference uses the public revision below. It supports
`instantiate --sp2k-kondo` with an explicit impurity spin; the version
string 2026.12 alone does not establish support. With the
[build prerequisites](https://github.com/rokzitko/nrgljubljana/blob/498278e2185dcaab8cfe569d5ba7cc3093949693/README.md#requirements)
installed, the following uses a private build directory:

```sh
git clone https://github.com/rokzitko/nrgljubljana.git runs/nrgljubljana
git -C runs/nrgljubljana checkout --detach 498278e2185dcaab8cfe569d5ba7cc3093949693
cmake -S runs/nrgljubljana -B runs/build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PWD/runs/prefix" -DSYM_MORE=ON -DSYM_ALL=OFF \
  -DNRGLJUBLJANA_ENABLE_MATHEMATICA=OFF -DBuild_Tests=OFF
cmake --build runs/build --target nrg instantiate --parallel 4
export PATH="$PWD/runs/build/tools:$PWD/runs/build/c++:$PATH"

# Replay the 16 primary runs, checking the unaveraged shells.
python -m packe verify kondo-001 --nrg --jobs 4 --report runs/kondo-001-check.json

# Regenerate the 64-run study and verify the resulting archive.
python -m packe generate kondo-001 --jobs 4 --output runs/kondo-001.h5
python -m packe verify kondo-001 --reference runs/kondo-001.h5
```

Native inputs, logs and outputs are preserved under `runs/kondo-001/`.
To repeat just the reduction, supply the printed sweep directory to
`generate --from-runs` and choose a new output file. The native replay
tolerance of $10^{-8}$ applies to reproducibility of the same procedure.
