# Matched Wilson chains

The [calculation](../packe/chains.py) uses NRG Ljubljana at
[498278e](https://github.com/rokzitko/nrgljubljana/tree/498278e2185dcaab8cfe569d5ba7cc3093949693)
with Z discretization and $z=i/8$, $i=1,\ldots,8$. The energy unit is the
half-bandwidth $D=1$. Use $k_B=\hbar=g\mu_B=1$ and zero chemical potential.
The [shell schedule](kondo-001/#numerical-procedure) samples
$T_j/D=10^{-j/2}$ at the specified indices without interpolation. Each twist
has its own $\bar\beta$ close to the target, with equal $\bar\beta$ and
opposite shell parity for $z$ and $z+1/2$. Default settings:

| Series | $\Lambda$ | Multiplets | Target $\bar\beta$ |
|---|---:|---:|---:|
| primary | $10^{1/3}$ | 1000 | 1.6 |
| coarser | $10^{1/2}$ | 1000 | 1.6 |
| fewer | $10^{1/3}$ | 700 | 1.6 |
| window | $10^{1/3}$ | 1000 | 2.0 |

`native/<series>/<twist>/td` contains $T/D,S,\langle S_z^2\rangle,
\langle S_z\rangle$ for the **whole** shell, starting with the impurity
and one bath orbital per channel. `xi` contains the bath hoppings, including
the unused last coefficient. We reconstruct them from the bath and check
the first shell by direct diagonalization. For each selected shell, we
subtract the entropy and spin variance of the **untruncated** free chain,
computed from its paired single-particle eigenvalues. The full-system
truncation error therefore enters without cancellation. `thermo/S_imp`
and `thermo/Tchi_imp` are the twist averages of

$$
S-S_0,\qquad
\langle S_z^2\rangle-\langle S_z\rangle^2
-\langle S_{z,0}^2\rangle,
$$

where the host is unpolarized. The second quantity is $T$ times the response
to an additional **uniform** field. `thermo/T` gives the descending grid.
The same subtraction applies to each identical channel of a multiband bath.

Each `uncertainty/<path>` is an empirical absolute sensitivity, not a
confidence interval. Sum the absolute differences between the primary
mean and each alternate series, plus the largest difference between a
parity-pair mean and the primary mean. For real-frequency densities use
half the difference between odd- and even-index twist means instead of
the pair spread and add the larger of the two width shifts.
`convergence/<variant>/<path>` contains the alternate means (`twist` gives
the spread). Common systematic errors may exceed this estimate.

## Reproduction

Follow the [pinned build](kondo-001/#reproduction) through configuration.
From the repository root with the [dependencies](../README.md#reproduce-the-reference):

```sh
cmake --build runs/build --target nrg nrginit++ --parallel 4
export PATH="$PWD/runs/build/nrginit++:$PWD/runs/build/c++:$PATH"
id=kondo-003
python -m packe verify "$id"
python -m packe verify "$id" --nrg --jobs 4 --report "runs/$id-check.json"
python -m packe generate "$id" --jobs 4 --output "runs/$id.h5"
python -m packe verify "$id" --reference "runs/$id.h5"
```

Replace `id` by the desired entry. Offline verification checks input
digests and repeats the reduction. It checks all positive physical grids,
including the spectral resolution, to relative tolerance $10^{-13}$;
the analytical limits and Bethe-ansatz precision estimates must match
exactly in binary64. `--nrg` repeats the primary calculations
and compares the archived native arrays at absolute tolerance $10^{-8}$.
Generation runs all series. Supply `--from-runs <directory>` to `generate`
to reuse the printed sweep directory. Inputs and original logs stay in
`runs/`. The [archive code](../packe/sweep.py) hashes the sorted JSON
mapping of run names to filenames and SHA-256 digests of the input texts.
The native digest covers each sorted dataset path and its little-endian
binary64 values in row-major order.
