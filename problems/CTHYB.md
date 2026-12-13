# Independent finite-band CT-HYB checks

The [calculation](../packe/cthyb.py) uses the [TRIQS continuous-time
hybridization expansion solver](https://github.com/TRIQS/cthyb/tree/3.3.0)
for [siam-004](siam-004/), [siam-005](siam-005/) and [siam-006](siam-006/).
The input is the physical YAML specification. There is no Wilson chain.
For spin $\sigma=\pm1$ the input propagator is

$$
G_{0\sigma}^{-1}(z)=z-\epsilon_d+\sigma h-
\frac{\Gamma}{\pi}\log\frac{z+D}{z-D}.
$$

Use the principal logarithm separately on each side of the real axis.
The interaction is $U n_\uparrow n_\downarrow$. From the reduced density
matrix compute the total dot occupation, double occupation and local $S_z$.
At zero field spin symmetry fixes $\langle S_z\rangle=0$ independently.
We use the same thermal ensemble as NRG, at $\beta D=100,10^{5/2}$.

Each `cthyb.json` contains 16 independently seeded serial replicas per
temperature, with 6000 warm-up cycles and 80000 measurement cycles of
30 updates. We use norm weighting, 2048 positive Matsubara frequencies
and 20001 imaginary-time points. The errors below are sample standard
deviations across replicas divided by four. They measure sampling noise,
not discretization or equilibration bias. The checks require agreement
within five such standard errors plus the NRG sensitivity. The three
observables within a replica are correlated.

| Entry | Observable at $\beta D=100$ | CT-HYB | Standard error | NRG |
|---|---|---:|---:|---:|
| siam-004 | $n_d$ | 0.933735 | 0.000338 | 0.934096 |
| siam-005 | double occupation | 0.022639 | 0.000122 | 0.022378 |
| siam-006 | $S_z$ | 0.036198 | 0.000535 | 0.036491 |

The largest difference across both temperatures is 2.15 sampling standard
errors for mixed-valence double occupation. These checks do not determine
the accuracy of the real-frequency spectra or the colder temperatures.

## Reproduction

From the root, `python -m packe verify siam-004 --triqs` compares the
archived replicas without requiring TRIQS. To regenerate them in a separate
environment (repeat for the other two IDs):

```sh
conda create -p "$PWD/runs/cthyb" --override-channels -c conda-forge \
  python=3.12 triqs=3.3.3 triqs_cthyb=3.3.0 pyyaml h5py mpmath
id=siam-004
runs/cthyb/bin/python -m packe.cthyb "$id" --jobs 3 --output "runs/$id-mc.json"
python -m packe verify "$id" --cthyb-file "runs/$id-mc.json" --report "runs/$id-comparison.json"
```

Independent chains run as separate processes, without MPI. Different builds
can give different Markov chains even at the same seed. Compare replica
statistics rather than individual samples.
