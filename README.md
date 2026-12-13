# packe

**packe is a community effort to build and verify reference data for quantum
impurity problems.** Each entry specifies the Hamiltonian, ensemble, units
and observables independently of the solver, and supplies numerical values,
uncertainty estimates and executable checks. The current entries are
candidates for [independent scientific review](problems/REVIEW.md).
The [observable assessments](problems/EVALUATION.md) identify which
parameter ranges are well resolved and where better data are needed.

## Contribute results

We welcome results from any impurity solver, analytical solutions and
independent checks. A single data point can help. For example, can you
reproduce the [interorbital spin correlation](problems/hund-002/) at
$T/D=0.01$? Discrepancies are particularly useful.

[Open an issue](https://github.com/rokzitko/packe/issues/new) or send a
pull request. Give the problem ID and revision, the observable and its
normalization, your parameters, result and uncertainty. Describe your
method, including the solver version and inputs where applicable. See
[Check another solver](#check-another-solver) for comparison formats.

### A commitment from Rok Žitko

I will work towards convergence of the existing
[NRG Ljubljana](https://github.com/rokzitko/nrgljubljana) results by
refining the logarithmic discretization ($\Lambda\to 1$), retaining more
states at each truncation step, averaging over more $z$ shifts and
narrowing the spectral broadening. I’ll report how each observable
changes as I refine these settings, including where convergence remains
uncertain.

## Catalogue

With Pandoc installed, run `python -m packe site --output runs/site`
and open `runs/site/index.html`. Search by model, HDF5 path, parameter
or method, and filter by observable and numerical assessment. The data
count includes datasets with at least one matching range. Select the count
to see the assessment. Each model page includes the equations,
data downloads and [assessed ranges](problems/EVALUATION.md). The site works
offline and checks local links, anchors and math conversion during generation.
Choose a new directory for each build.

| Problem | Revision | System | Reference |
|---|---:|---|---|
| [siam-001](problems/siam-001/) | 1 | Anderson impurity in a local field, two discrete bath levels | Full diagonalization, checked with NRG Ljubljana and TRIQS archives |
| [siam-002](problems/siam-002/) | 1 | Symmetric Anderson impurity, flat band of finite width | NRG Ljubljana impurity thermodynamics with a convergence study |
| [kondo-001](problems/kondo-001/) | 1 | Spin-$`1/2`$ Kondo impurity, two identical flat bands | NRG Ljubljana thermodynamics and a boundary-CFT entropy check |
| [sc-001](problems/sc-001/) | 1 | Anderson impurity between two superconductors, infinite-gap limit | Analytic Josephson current and Nambu spectra, checked by ED and NRG Ljubljana |
| [hund-001](problems/hund-001/) | 1 | Two-orbital Kanamori impurity, two shared bath levels | Spin multiplets and orbital Green functions, checked with NRG Ljubljana and TRIQS archives |
| [holstein-001](problems/holstein-001/) | 1 | Anderson–Holstein atom, one vibrational mode | Thermal sidebands and connected displacement response, checked by ED and NRG Ljubljana |
| [pseudogap-001](problems/pseudogap-001/) | 1 | Resonant level, square-root pseudogap | Continuum thermodynamics, local spectrum and bound states, checked by bath quadrature and NRG Ljubljana |
| [quench-001](problems/quench-001/) | 1 | Sudden gate shift of the Anderson impurity in `siam-001` | Occupation dynamics, work probabilities and Loschmidt echo, checked with time-dependent NRG Ljubljana |
| [ssh-001](problems/ssh-001/) | 1 | Resonant level coupled to a dimerized chain | Boundary modes, impurity thermodynamics and local spin response, checked by open-chain ED and NRG Ljubljana |
| [soc-001](problems/soc-001/) | 1 | Spin-mixing dimer with complex hopping, two bath orbitals | Matrix Green function, self-energy and circulating current, checked by ED, NRG Ljubljana and TRIQS archives |
| [rlm-001](problems/rlm-001/) | 1 | Resonant level, finite flat band | Exact continuum Green function and spin spectrum, with NRG spectral calibration |
| [siam-003](problems/siam-003/) | 2 | Symmetric Anderson impurity of `siam-002` | Direct and Dyson spectra, static local response and real-axis and finite-resolution self-energies |
| [kondo-002](problems/kondo-002/) | 1 | Overscreened impurity of `kondo-001` | Electron and T-matrix spectra, thermal scattering and the half-unitary limit |
| [kondo-003](problems/kondo-003/) | 1 | Exactly screened spin 1/2 | Single-channel thermodynamics, FDM spectra and thermal scattering |
| [kondo-004](problems/kondo-004/) | 1 | Underscreened spin 1 | Residual spin, logarithmic approach to unitary scattering |
| [siam-004](problems/siam-004/) | 1 | Asymmetric continuum Anderson impurity | Screening and charge fluctuations |
| [siam-005](problems/siam-005/) | 1 | Mixed-valence Anderson impurity | Entropy, spin response and valence |
| [siam-006](problems/siam-006/) | 1 | Local field on the symmetric impurity | Magnetization and connected uniform susceptibility |
| [atom-001](problems/atom-001/) | 1 | Symmetric Hubbard atom | Exact self-energy pole and connected responses |
| [atom-002](problems/atom-002/) | 1 | Asymmetric Hubbard atom | Thermal transfer of spectral weight |
| [atom-003](problems/atom-003/) | 1 | Hubbard atom in a field | Spin-resolved poles and magnetization |
| [siam-007](problems/siam-007/) | 1 | Explicit two-site Wilson bath | Full star ED and direct chain NRG with no truncation |
| [holstein-002](problems/holstein-002/) | 1 | Hybridized Anderson–Holstein impurity | Screening, phonon occupation and charge–displacement correlation |
| [pseudogap-002](problems/pseudogap-002/) | 1 | Interacting pseudogap, $r=1/4$ | Local moment, symmetric strong coupling and finite-temperature flow reversal |
| [siam-008](problems/siam-008/) | 1 | Wide-band Anderson scaling sequence | Susceptibility and entropy slope against the Bethe ansatz |
| [kondo-005](problems/kondo-005/) | 1 | Overscreened spin 1/2, full density matrix | Real-frequency scattering and complex T-matrix at fixed resolution |
| [sc-002](problems/sc-002/) | 1 | Symmetric Anderson impurity in a finite-gap BCS band | Subgap excitation and singlet–doublet transition |
| [hund-002](problems/hund-002/) | 1 | Two Hund-coupled Anderson orbitals with unequal widths | Two-stage screening and interorbital spin correlation |

The equilibrium finite-bath entries [siam-001](problems/siam-001/), [hund-001](problems/hund-001/)
and [soc-001](problems/soc-001/)
contain all many-body energies, thermodynamics, occupations, spectral weights
and Matsubara Green functions. The [Kanamori dimer](problems/hund-001/) includes
spin exchange, pair hopping and off-diagonal orbital spectra.
The [spin-mixing dimer](problems/soc-001/) tests all 16 spin-orbital components
of the self-energy using both Dyson's equation and the equation of motion.
The flat-band thermodynamics entries follow the entropy and
uniform spin susceptibility through [screening](problems/siam-002/) and
[overscreening](problems/kondo-001/). They include the underlying shell data
and sensitivity to numerical settings. The [pseudogap resonant level](problems/pseudogap-001/)
has an exact continuum solution with residual entropy $\ln 2$ and
$T\chi_{\mathrm{imp}}\to 1/16$. The [superconducting atom](problems/sc-001/)
has a singlet–doublet crossing at phase difference $\pi/2$, with a spectral
line at exactly zero energy. The [Anderson–Holstein atom](problems/holstein-001/)
provides an infinite-oscillator reference for testing phonon cutoffs.
The [gate quench](problems/quench-001/) follows the closed system in real time
and resolves the rare events that enter the Jarzynski equality.
In the [dimerized chain](problems/ssh-001/), changing the termination reverses
the sign of the residual impurity entropy while leaving the bulk bands intact.
For continuum dynamics the [flat-band resonant level](problems/rlm-001/)
measures NRG spectral errors against the exact solution. The
[interacting Anderson model](problems/siam-003/) distinguishes real-axis
spectra from complex response functions at fixed resolution. The
[two-channel scattering problem](problems/kondo-002/) tests the vanishing
single-electron amplitude independently of the residual entropy.
For [four interacting Anderson models](problems/CTHYB.md), independently
seeded TRIQS/CT-HYB calculations check charge, double occupation, spin
polarization and Hund alignment directly in the continuum.

## Reproduce the reference

From the repository root with Python 3.11 or later:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m packe list
python -m packe audit
python -m packe evaluate siam-003 --observable spectral/A_dyson
python -m packe verify siam-001
python -m packe verify siam-002
python -m packe verify kondo-001
python -m packe verify sc-001
python -m packe verify hund-001
python -m packe verify holstein-001
python -m packe verify pseudogap-001
python -m packe verify quench-001
python -m packe verify ssh-001
python -m packe verify soc-001
python -m packe verify rlm-001
python -m packe verify siam-003
python -m packe verify kondo-002
python -m unittest discover -s tests -v
```

Verification works offline after installation. For `siam-001` and `hund-001`
it recomputes all 19 and 27 datasets, respectively, at two working precisions
and checks spectral moments. For `siam-002` and `kondo-001` it reconstructs the
Wilson chains, checks the interacting seed and free host, then repeats the
subtractions, twist averages and uncertainty calculation from archived NRG data.
For `kondo-001` it also diagonalizes the 512-state first extension and compares
the low-temperature impurity entropy with $\tfrac12\ln 2$.
For `sc-001` it evaluates the analytic solution at two precisions and checks
the spectral weights and Green functions by independent diagonalization.
For `holstein-001` it bounds the omitted sideband weight and compares the
analytic solution with diagonalization in the bare oscillator basis.
For `pseudogap-001` it evaluates the finite-band resolvent and thermodynamic
spectral shift, then checks them against an independent 704-level bath.
For `quench-001` it checks the forward and reverse work distributions and
compares both time traces with direct propagation in the full Fock space.
For `ssh-001` it solves the semi-infinite chain at both terminations and
compares the results with diagonalization of 97- and 98-site baths.
For `soc-001` it evaluates 25 datasets at two precisions in the spin-$`x`$
basis and independently checks them in the original spin-$`z`$ basis.
For `rlm-001` it evaluates the finite-band resolvent and spin bubble at
two precisions, then checks them by independent quadrature. For `siam-003`
and `kondo-002` it reconstructs the Wilson chains and repeats the spectral
and uncertainty calculations from signed NRG bins and response tables.

To generate a separate copy of the exact-diagonalization reference and verify it:

```sh
python -m packe generate siam-001 --output runs/recomputed.h5
python -m packe verify siam-001 --reference runs/recomputed.h5
```

Generated references and JSON reports require new file names. HDF5 provenance
includes the generating environment, so two valid calculations can have different
file hashes.

## Native calculations and independent checks

```sh
python -m packe verify siam-001 --nrg --triqs --report runs/comparison.json
python -m packe verify hund-001 --nrg --triqs --report runs/dimer-comparison.json
python -m packe verify soc-001 --nrg --triqs --report runs/soc-comparison.json
```

- `--nrg` runs [NRG Ljubljana](https://github.com/rokzitko/nrgljubljana) natively.
  For the Anderson models put `nrginit++` and `nrg` from the 2026.12 series on `PATH`
  ([source build](https://github.com/rokzitko/nrgljubljana#advanced-compilation-from-source)).
  Each run preserves its inputs, logs and outputs under `runs/<problem>/nrg-*/`.
  All three calculations above use exact chains, full state retention and direct FDM
  Matsubara evaluation. For `soc-001` use [a build with `SYM_ALL=ON`](problems/soc-001/#reproduction)
  for charge-only `U1` symmetry.
- `--triqs` downloads the AtomDiag and PyED HDF5 archives from the pinned
  [TRIQS benchmarks](https://github.com/TRIQS/benchmarks/tree/e51cbe48ac0e7106c5b9e0b1b80e17af58e4548f).
  For `siam-001` and `hund-001` it also downloads the Pomerol archive.
  It verifies their SHA-256 digests on every use and caches them under `runs/`.
  Reading the archives requires only the Python dependencies above. The
  case notes explain the Pomerol residue cutoff for
  [scalar](problems/siam-001/#cross-checks) and [matrix](problems/hund-001/#cross-checks) spectra.

Either option can be used separately. The saved comparisons for
[siam-001](problems/siam-001/validation.json), [hund-001](problems/hund-001/validation.json)
and [soc-001](problems/soc-001/validation.json)
record the input hashes, program versions and maximum deviations by observable.

For `siam-002`, use a build with `SYM_MORE=ON` for spin and isospin symmetry.
The first command below repeats the 16 primary runs; the second runs the full
80-calculation [convergence study](problems/siam-002/#numerical-procedure).

```sh
python -m packe verify siam-002 --nrg --jobs 4
python -m packe generate siam-002 --jobs 4 --output runs/continuum.h5
```

For `kondo-001`, use `instantiate` with `--sp2k-kondo` support and `nrg` with
`SYM_MORE=ON`. See the [pinned build and reproduction commands](problems/kondo-001/#reproduction).
The primary replay uses 16 runs and the full convergence study uses 64.

```sh
python -m packe verify kondo-001 --nrg --jobs 4
python -m packe generate kondo-001 --jobs 4 --output runs/kondo-001.h5
```

For `sc-001`, use `nrginit++` and `nrg` with `SYM_MORE=ON` for the
[seven untruncated calculations](problems/sc-001/#reproduction) in complex arithmetic.

```sh
python -m packe verify sc-001 --nrg
```

For `holstein-001`, `nrginit++` and `nrg` perform a
[phonon cutoff study](problems/holstein-001/#phonon-cutoff-study) with maximum
occupations 8, 16, 24 and 32. Each run is checked against ED at the same cutoff.

```sh
python -m packe verify holstein-001 --nrg --report runs/holstein-check.json
```

For `pseudogap-001`, `nrginit++` and `nrg` run 16 impurity/host pairs on
[two logarithmic meshes](problems/pseudogap-001/#nrg-ljubljana).
Every shell is compared with the untruncated free-fermion trace. The
twist-averaged impurity contributions are then compared with the continuum.

```sh
python -m packe verify pseudogap-001 --nrg --jobs 4 --report runs/pseudogap-check.json
```

For `quench-001`, the [TDNRG calculation](problems/quench-001/#nrg-ljubljana)
uses a fresh thermal checkpoint for each direction. It checks all 399 work
lines and 122 time points per direction without state truncation.

```sh
python -m packe verify quench-001 --nrg --report runs/quench-check.json
```

For `ssh-001`, `nrginit++` and `nrg` solve [four pairs of open chains](problems/ssh-001/#nrg-ljubljana)
with all states retained. The report gives the errors at matched chain lengths
and the deviations from the semi-infinite reference.

```sh
python -m packe verify ssh-001 --nrg --report runs/ssh-check.json
```

For the [flat-band calibration](problems/rlm-001/#nrg-ljubljana-calibration)
and [interacting SIAM](problems/siam-003/#reproduction), put `nrginit++`
and `nrg` on `PATH`. For [two-channel scattering](problems/kondo-002/#reproduction)
use `instantiate` and `nrg` from the pinned `SYM_MORE=ON` build.
The calibration uses all 24 native calculations. For each interacting
entry `verify --nrg` repeats the eight primary twists; `generate` runs the
full study (24 and 32 calculations, respectively).

```sh
python -m packe verify rlm-001 --nrg --jobs 4 --report runs/rlm-check.json
python -m packe verify siam-003 --nrg --jobs 4
python -m packe verify kondo-002 --nrg --jobs 4
python -m packe generate siam-003 --jobs 4 --output runs/siam-003.h5
python -m packe generate kondo-002 --jobs 4 --output runs/kondo-002.h5
```

## Check another solver

For `siam-001`, `holstein-001` and `pseudogap-001`, supply the electronic Green functions in
a whitespace-separated text file with five columns:

```text
# omega_n    Re G_up    Im G_up    Re G_down    Im G_down
```

Include either all 100 frequencies or all 50 positive frequencies, in increasing
order. Use the real values $\omega_n$ in column one and evaluate $G$ at $i\omega_n$.

```sh
python -m packe compare siam-001 my_G.dat --atol 1e-10
```

The command reports the maximum complex absolute error per spin. It exits with
nonzero status on an incomplete or mismatched grid, nonfinite data or an error
above `--atol` (default $10^{-12}$). The grid tolerance is $10^{-13}$.
For stochastic data this is a numerical comparison, not a statistical test.

For [holstein-001](problems/holstein-001/#comparing-another-solver), the
connected displacement susceptibility uses three columns `nu ReChi_X ImChi_X`
at all 50 nonnegative bosonic frequencies, including zero.

```sh
python -m packe compare holstein-001 displacement.dat --atol 1e-10
```

For [hund-001](problems/hund-001/#comparing-another-solver), use the fermionic
grid above and give the real and imaginary parts of each orbital
matrix element in order `00 01 10 11`, first for spin up, then for spin down.

```sh
python -m packe compare hund-001 dimer.dat --atol 1e-10
```

For [soc-001](problems/soc-001/#comparing-another-solver), give $\omega_n$
followed by the $4\times4$ Green function, optionally the self-energy and
then the mixed correlator $\Sigma G$. Each matrix uses real/imaginary pairs
in row-major order, with indices $(0\uparrow,1\uparrow,0\downarrow,1\downarrow)$.

```sh
python -m packe compare soc-001 matrix.dat --atol 1e-10
```

For impurity thermodynamics, provide the three columns `T/D S_imp Tchi_imp` in
decreasing temperature order: all 11 temperatures for [siam-002](problems/siam-002/)
or all 12 for [kondo-001](problems/kondo-001/) and [pseudogap-001](problems/pseudogap-001/).
Omit the separate low-temperature diagnostics and zero-temperature limits.
The temperature tolerance is relative, $10^{-13}$. `--atol` applies to both
dimensionless observables. Choose it for the intended comparison. The
flat-band references include pointwise NRG uncertainty estimates in HDF5.

```sh
python -m packe compare siam-002 thermodynamics.dat --atol 1e-3
python -m packe compare kondo-001 two-channel.dat --atol 3e-3
```

For [rlm-001](problems/rlm-001/#comparing-another-solver) and
[siam-003](problems/siam-003/#comparing-another-solver), supply `omega A [B]`
for the per-spin and local spin spectra, or `omega eta ReG ImG` at
$\eta=0.3\omega$, optionally followed by `ReSigma ImSigma` for `siam-003`.
For [kondo-002](problems/kondo-002/#comparing-another-solver) use `omega X Y`
in increasing frequency order or `T X Y` in decreasing temperature order.
The two columns measure the local-electron and exchange-vertex densities
in the normalizations of the entry. These three entries use a relative
grid tolerance of $10^{-13}$, including the resolution. For the NRG
references, consult the pointwise uncertainties when choosing `--atol`.

```sh
python -m packe compare rlm-001 spectra.dat --atol 1e-10
python -m packe compare siam-003 resolved.dat --atol 1e-8
python -m packe compare kondo-002 transport.dat --atol 1e-8
```

For the [pseudogap spectrum](problems/pseudogap-001/#comparing-another-solver),
give `omega/D D*A` per spin at all 18 positive in-band energies:

```sh
python -m packe compare pseudogap-001 spectrum.dat --atol 1e-10
```

For [sc-001](problems/sc-001/#comparing-another-solver), supply either the
signed singlet–doublet splitting, pair amplitude and current at all seven
phases, or all four Nambu components on the Matsubara grid:

```sh
python -m packe compare sc-001 junction.dat --atol 1e-10
python -m packe compare sc-001 nambu.dat --atol 1e-10
```

For [quench-001](problems/quench-001/#comparing-another-solver), give both
directions (0 forward, 1 reverse) as `direction t n_up n_down double ReG ImG echo`
or `direction W p`. Here $G$ is the thermal Loschmidt amplitude. The work
comparison applies `--atol` to $W$ and $\ln p$ so it tests the small probabilities.

```sh
python -m packe compare quench-001 dynamics.dat --atol 1e-12
python -m packe compare quench-001 work.dat --atol 1e-10
```

For [ssh-001](problems/ssh-001/#comparing-another-solver), use
`end T S_imp Tchi_imp Tchi_loc` for thermodynamics or `end nu chi_loc` for
the local spin response, including the static value. Give the weak-first
block (0) before the strong-first block (1). Separate tables test the gap
poles, continuum spectrum and Matsubara hybridization and Green function.

```sh
python -m packe compare ssh-001 spin.dat --atol 1e-10
```

## Reference policy

1. **Identify the physical problem.** A stable ID fixes the Hamiltonian, bath,
   parameters, ensemble and units. A change to the physical problem gets a new ID.
   Record the ID, revision and repository revision when citing a result.
2. **Evaluate each observable.** State its normalization, domain and numerical
   resolution. Give the evidence for the quoted precision, including unresolved
   discrepancies. Distinguish exact identities, numerical estimates of systematic
   error and sampling uncertainty. Solver acceptance tolerances serve a separate purpose.
3. **Keep the evidence reproducible.** Supply the calculation, independent checks,
   source references and a machine-readable comparison report. Each correction to
   published data increments the entry revision and documents the affected results.
   Candidate entries require scientific review before release as recommended values.
   The [review procedure](problems/REVIEW.md) records independent decisions
   for individual observables and parameter ranges.
4. **Freeze the cited data.** [Version records](problems/RELEASE.md) identify
   the source commit, all entry revisions and SHA-256 digests. Cite a candidate
   by its version and source commit, and a published edition by its version DOI.
