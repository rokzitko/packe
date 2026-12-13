# siam-002 · Screening in the symmetric Anderson model

Revision 1 · Candidate for review · [Parameters](problem.yaml) · [Data](reference.h5) · [Verification](validation.json)

This entry follows the crossover from a fluctuating orbital to a screened
impurity in a flat band. The Hamiltonian and observables are those of
[NRG_SIAM, lesson 2](https://github.com/rokzitko/NRG_SIAM/tree/ea58106e7350740252c576cb96eeb69c946aeb2a/02_thermodynamics).
The reference values are numerical estimates from NRG Ljubljana at finite
discretization and truncation. All calculations sample the same physical
temperatures without interpolation.

## Physical problem

Take the chemical potential and field to be zero. In units $k_B=\hbar=g\mu_B=1$,

$$
H = \sum_{k\sigma}\epsilon_k c^\dagger_{k\sigma}c_{k\sigma}
  +\epsilon_d\sum_\sigma n_{d\sigma} + U n_{d\uparrow}n_{d\downarrow}
  +\sum_{k\sigma}(V_k c^\dagger_{k\sigma}d_\sigma+\mathrm{H.c.}).
$$

Here $n_{d\sigma}=d^\dagger_\sigma d_\sigma$ and $\sigma=\uparrow,\downarrow$.
The half-bandwidth $D=1$ sets the energy unit. The per-spin hybridization is

```math
\Gamma(\omega) = \pi\sum_k |V_k|^2\delta(\omega-\epsilon_k)
   = \Gamma\,\Theta(D-|\omega|),\qquad \Gamma/D=0.01 .
```

The band has hard edges. In particular, the real part of the retarded
hybridization is $(\Gamma/\pi)\ln|(\omega+D)/(\omega-D)|$.
The impurity is particle-hole symmetric, $U/D=0.1$ and
$\epsilon_d/D=-0.05$. NRG Ljubljana uses `delta` $=\epsilon_d+U/2=0$.
An additive constant in the Hamiltonian cancels from both observables.

For grand-canonical thermal averages define

$$
S_{\rm imp}=S_{\rm full}-S_{\rm host},\qquad
T\chi_{\rm imp}=\langle S_{z,\rm tot}^2\rangle_{\rm full}
                -\langle S_{z,\rm host}^2\rangle_{\rm host}.
$$

`full` includes the impurity. `host` is the band alone, with the impurity
orbital removed. The second difference measures the **uniform** susceptibility
contribution: the probe field couples to every spin, with the same $g$ factor.
The mean spin vanishes and total $S_z$ is conserved. A field restricted to the
impurity measures a different response.

## Results

The grid is $T_j/D=10^{-j/2}$ for $j=1,\ldots,11$. The table shows selected
points and the estimated absolute numerical errors $u$. The HDF5 file contains
all points and the separate convergence tests.

| $T/D$ | $S_{\rm imp}$ | $u(S_{\rm imp})$ | $T\chi_{\rm imp}$ | $u(T\chi_{\rm imp})$ |
|---:|---:|---:|---:|---:|
| $10^{-0.5}$ | 1.36494 | 0.00026 | 0.132623 | 0.000047 |
| $10^{-1}$ | 1.29951 | 0.00051 | 0.146508 | 0.000022 |
| $10^{-2}$ | 0.768127 | 0.000097 | 0.1806651 | 0.0000070 |
| $10^{-3}$ | 0.586174 | 0.000039 | 0.1307883 | 0.0000077 |
| $10^{-4}$ | 0.253425 | 0.000047 | 0.0421393 | 0.0000051 |
| $10^{-5}$ | 0.0323888 | 0.0000071 | 0.00492240 | 0.00000085 |
| $10^{-5.5}$ | 0.0102848 | 0.0000022 | 0.00156022 | 0.00000030 |

At high temperature the free orbital has entropy $\ln 4$ and $T\chi=1/8$.
On cooling, charge fluctuations are suppressed and $T\chi_{\rm imp}$ rises,
reaching about $0.181$ on this grid. The model does not have a well-developed
free-spin plateau at $1/4$. At the lowest two temperatures, both
$S_{\rm imp}/T$ and $\chi_{\rm imp}$ vary by less than 0.5%, consistent with
a screened Fermi liquid.

## Numerical procedure

The [calculation](../../packe/continuum.py) uses NRG Ljubljana 2026.12,
the native flat band, [Z discretization](https://doi.org/10.1103/PhysRevB.79.085106)
and `ISO` symmetry (spin and isospin SU(2)). The impurity couples to Wilson
orbital $f_0$ with amplitude $\sqrt{2D\Gamma/\pi}$. At each twist $z=i/8$,
$i=1,\ldots,8$, the `SIAM` and `CLEAN` runs use identical Wilson coefficients,
shell temperatures and truncation settings. We subtract the `td` entropy and
spin variance at each selected shell, then take the arithmetic mean over twists.
These are [conventional shell thermodynamics](https://doi.org/10.1103/PhysRevB.21.1003).

| Series | $k$ | $\Lambda=10^{1/k}$ | `keep` | Last site | Purpose |
|---|---:|---:|---:|---:|---|
| `primary` | 4 | 1.77828 | 1500 | 45 | Central values |
| `medium` | 3 | 2.15443 | 1500 | 34 | Discretization |
| `coarse` | 2 | 3.16228 | 1500 | 23 | Discretization |
| `fewer` | 4 | 1.77828 | 1000 | 45 | State truncation |
| `earlier` | 4 | 1.77828 | 1500 | 45 | One fewer host orbital at each temperature |

`keep` counts symmetry multiplets; `safeguard=1e-7` permits additional
near-degenerate multiplets. Each series comprises 16 diagonalization runs.
The seed, $N=0$, contains $f_0$ and, for `SIAM`, the impurity. Shell $N$
ends at $f_N$. Its effective temperature is

$$
T_N/D = c_\Lambda\Lambda^{(3-N)/2-z}/\bar\beta,\qquad
c_\Lambda=(1-\Lambda^{-1})/\ln\Lambda .
$$

Set $N_j=kj+b$, where $b$ is the nearest integer to
$3-2z+2\log_\Lambda(c_\Lambda/1.4)$. Reduce $b$ by one for `earlier`.
With $\bar\beta=c_\Lambda\Lambda^{(3-b)/2-z}$ the shell grid hits every
$T_j$ exactly in real arithmetic. Twists $z$ and $z+1/2$ have the same
$\bar\beta$ and sample opposite shell parities. At the lowest temperature
the range of $T\chi_{\rm imp}$ across individual primary twists is
$1.66\times10^{-3}$; across the four pair means it is $3.10\times10^{-7}$.

## Uncertainty and checks

For each observable at each temperature let $X$ be the primary mean,
$\delta_r=|X_r-X|$ for series $r$, and $P_i$ the mean of the primary results
at twists $i/8$ and $(i+4)/8$, $i=1,\ldots,4$. We report

$$
u(X)=\max(\delta_{\rm medium},\delta_{\rm coarse})
     +\delta_{\rm fewer}+\delta_{\rm earlier}+\max_i |P_i-X|.
$$

This sums observed sensitivities to discretization, retention, shell choice
and twist sampling. The last term also covers the change on using only
$z=1/4,1/2,3/4,1$. This estimate has no statistical confidence level. It does
not bound common biases of the NRG approximation. The data are at finite
$\Lambda$; no fit to $\Lambda\to1$ or $T\to0$ was performed.

The [offline checks](../../packe/thermo.py) include:

- The exact interacting $d+f_0$ dimer trace and free $f_0$ trace.
  The tests also compare the first extension at $z=1$ with star-basis ED.
- A 200-decimal-digit Lanczos reconstruction of the Wilson hoppings from the
  analytic logarithmic star. The largest relative discrepancy across the
  five series was $6.7\times10^{-16}$.
- An untruncated free-fermion trace at every sampled host shell. Over the
  primary twists, NRG differs by at most $1.41\times10^{-6}$ in host entropy
  and $4.13\times10^{-8}$ in host spin variance. The acceptance limits for
  all series are $2\times10^{-5}$ and $10^{-6}$, respectively. These residuals
  test the host calculation, not the accuracy of the interacting continuum limit.

## Files and reproduction

`reference.h5` uses `S_imp` and `Tchi_imp` as observable names:

| Path | Contents |
|---|---|
| `thermo/T`, `thermo/<observable>` | Temperatures in units of $D$ and central values, 11 rows each |
| `uncertainty/<observable>` | Pointwise $u(X)$; its maximum is also stored on the central dataset |
| `convergence/<series>/<observable>` | Alternative series means, including the `four_twists` subset |
| `convergence/pair_spread/<observable>` | Maximum deviation of a pair mean from the primary mean |
| `shells/<series>/SIAM`, `shells/<series>/CLEAN` | Original columns $(T/D,S,\langle S_z^2\rangle)$, indexed by twist, shell and column |
| `shells/<series>/xi` | Common hoppings in units of $D$, including the unused final coefficient |

The `shells/<series>` attributes give $\Lambda$, `keep`, the eight $\bar\beta$
values and the selected shell indices. The file records the model, versions
and checksums. `inputs_sha256` hashes the concatenated hexadecimal SHA-256
digests of `param` in the series order above, then increasing twist, then
`SIAM` before `CLEAN`.

From the repository root, after [installing the dependencies](../../README.md#reproduce-the-reference):

```sh
# Offline: repeat the checks and the reduction of all 80 archived runs.
python -m packe verify siam-002

# Native: repeat the primary series and compare the unaveraged shell tables.
python -m packe verify siam-002 --nrg --jobs 4 --report runs/siam-002-check.json

# Native: regenerate all five series in a new run directory and verify the result.
python -m packe generate siam-002 --jobs 4 --output runs/siam-002.h5
python -m packe verify siam-002 --reference runs/siam-002.h5
```

Native runs require `nrginit++` and `nrg` with `SYM_MORE=ON`. The full sweep
took about 5.5 minutes with four workers on the arm64 Mac used here. The CLI
prints the directory under `runs/siam-002/` containing all inputs and outputs.
To repeat the reduction alone, pass that directory to `generate` with
`--from-runs` and a new output name. The native replay tolerance of $10^{-8}$
is for numerical reproducibility of the same procedure, separate from $u(X)$.
