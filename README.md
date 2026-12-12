# packe

**Reference data for quantum impurity problems.** Each entry specifies a Hamiltonian,
an ensemble and a set of observables, and supplies numerical values, uncertainty
estimates and executable checks. The model definition is independent of the solver.

## Catalogue

| Problem | Revision | System | Reference |
|---|---:|---|---|
| [siam-001](problems/siam-001/) | 1 | Anderson impurity in a local field, two discrete bath levels | Full diagonalization, checked with NRG Ljubljana and TRIQS archives |

`siam-001` is the first candidate for review. Its [HDF5 data](problems/siam-001/reference.h5)
contain all 64 many-body energies, thermodynamics, local occupations, discrete
spectral weights and spin-resolved Matsubara Green functions.

## Reproduce the reference

From the repository root with Python 3.11 or later:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m packe list
python -m packe verify siam-001
python -m unittest discover -s tests -v
```

Verification works offline after installation. It recomputes all 19 datasets
from [problem.yaml](problems/siam-001/problem.yaml) at two working precisions,
checks spectral moments and compares every stored value, grid and error estimate.
The tests include the noninteracting resolvent, the interacting atomic limit and
the reconstruction of the Matsubara data from the discrete spectrum.

To generate a separate copy and verify it:

```sh
python -m packe generate siam-001 --output runs/recomputed.h5
python -m packe verify siam-001 --reference runs/recomputed.h5
```

Generated references and JSON reports require new file names. HDF5 provenance
includes the generating environment, so two valid calculations can have different
file hashes.

## Independent checks

```sh
python -m packe verify siam-001 --nrg --triqs --report runs/comparison.json
```

- `--nrg` runs [NRG Ljubljana](https://github.com/rokzitko/nrgljubljana) natively.
  Put `nrginit++` and `nrg` from the 2026.12 series on `PATH`
  ([source build](https://github.com/rokzitko/nrgljubljana#advanced-compilation-from-source)).
  Each run preserves its inputs, logs and outputs under `runs/siam-001/nrg-*/`.
  This case uses an exact finite chain, full state retention and direct FDM Matsubara evaluation.
- `--triqs` downloads three small HDF5 archives from a pinned
  [TRIQS benchmark](https://github.com/TRIQS/benchmarks/tree/e51cbe48ac0e7106c5b9e0b1b80e17af58e4548f/SIAM_Discrete_Bath).
  It verifies their SHA-256 digests on every use and caches them under `runs/`.
  Reading the archives requires only the Python dependencies above. The
  [case notes](problems/siam-001/#cross-checks) explain the Pomerol residue cutoff.

Either option can be used separately. The [saved comparison](problems/siam-001/validation.json)
records the input hashes, program versions and maximum deviations by observable.

## Check another solver

Supply a whitespace-separated text file with five columns, in the case's energy units:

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
