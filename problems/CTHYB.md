# Independent finite-band CT-HYB checks

The [calculation](../packe/cthyb.py) uses the [TRIQS continuous-time
hybridization expansion solver](https://github.com/TRIQS/cthyb/tree/3.3.0)
for [siam-004](siam-004/), [siam-005](siam-005/), [siam-006](siam-006/)
and [hund-002](hund-002/).
The input is the physical YAML specification. There is no Wilson chain.
For spin $\sigma=\pm1$ the input propagator is

$$
G_{0\sigma}^{-1}(z)=z-\epsilon_d+\sigma h-
\frac{\Gamma}{\pi}\log\frac{z+D}{z-D}.
$$

Use the principal logarithm separately on each side of the real axis.
For one orbital the interaction is $U n_\uparrow n_\downarrow$. From the
reduced density matrix compute the dot occupation, double occupation and local $S_z$.
At zero field spin symmetry fixes $\langle S_z\rangle=0$ independently.

For the Hund impurity use four diagonal orbital-spin blocks with
$\epsilon_a=-U/2$, $\Gamma_a$ from the specification and $h=0$.
The interaction is $U\sum_a n_{a\uparrow}n_{a\downarrow}
-J_H\mathbf S_1\cdot\mathbf S_2$, including both spin flips. The
additive constant omitted from the charging term cancels from the
normalized local trace. Measure $C=\langle\mathbf S_1\cdot\mathbf S_2\rangle$
and, in the same replica, $3\langle S_{1z}S_{2z}\rangle-C$. The latter
vanishes by spin symmetry. This tests the longitudinal and transverse
contributions without treating their errors as independent.

All four models use the same thermal ensemble as NRG, at $\beta D=100,10^{5/2}$.

Each `cthyb.json` contains 16 independently seeded serial replicas per
temperature, with 6000 warm-up cycles and 80000 measurement cycles of
30 updates. We use norm weighting, 2048 positive Matsubara frequencies
and 20001 imaginary-time points. The errors below are sample standard
deviations across replicas divided by four. They measure sampling noise,
not discretization or equilibration bias. The checks require agreement
within five such standard errors plus the NRG sensitivity. Observables
within a replica are correlated. The seed sequence is reused across models.

| Entry | Observable at $\beta D=100$ | CT-HYB | Standard error | NRG |
|---|---|---:|---:|---:|
| siam-004 | $n_d$ | 0.933735 | 0.000338 | 0.934096 |
| siam-005 | double occupation | 0.022639 | 0.000122 | 0.022378 |
| siam-006 | $S_z$ | 0.036198 | 0.000535 | 0.036491 |
| hund-002 | $C$ | 0.136814 | 0.000316 | 0.137331 |

At $\beta D=10^{5/2}$, CT-HYB gives $C=0.150806\pm0.001150$ and NRG
gives $0.150196$ with sensitivity 0.001211. The spin-anisotropy diagnostic
differs from zero by 0.22 and 2.15 sampling standard errors at the two
temperatures. The largest discrepancy among the one-orbital checks is
2.15 standard errors for mixed-valence double occupation. These tests
do not establish the accuracy of spectra or colder temperatures.

## Reproduction

From the root, `python -m packe verify siam-004 --triqs` compares the
archived replicas without requiring TRIQS. To regenerate them in a separate
environment (repeat for the other three IDs):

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
