# hund-002 · Two-stage screening of a Hund impurity

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

## Physical problem

Use two independent spin-degenerate bands and one impurity orbital per
band, $a=1,2$. With $n_a=\sum_\sigma d^\dagger_{a\sigma}d_{a\sigma}$
and $\mathbf S_a=d_a^\dagger\boldsymbol{\sigma}d_a/2$ in spinor notation,

$$
\begin{aligned}
H={}&\sum_{ak\sigma}\epsilon_k c^\dagger_{ak\sigma}c_{ak\sigma}
+\sum_{ak\sigma}(V_{ak} c^\dagger_{ak\sigma}d_{a\sigma}+\mathrm{H.c.})\\
&+\frac{U}{2}\sum_a(n_a-1)^2-J_H\mathbf S_1\cdot\mathbf S_2,\\
\pi\sum_k |V_{ak}|^2\delta(\omega-\epsilon_k)
={}&\Gamma_a\Theta(D-|\omega|).
\end{aligned}
$$

Set $U/D=0.1$, $J_H/D=0.035$ and
$(\Gamma_1,\Gamma_2)/D=(0.022,0.006)$, with $\mu=h=0$ and
$k_B=g\mu_B=\hbar=1$. Both orbitals are particle-hole symmetric.
There is no interorbital charge interaction, hopping or pair transfer.
The isolated triplet has energy $-J_H/4$ relative to the charging term,
and the interorbital singlet lies $J_H$ higher. This is a different
Hamiltonian from the [finite Kanamori dimer](../hund-001/).

## Two screening stages

The table gives the primary averages and their absolute numerical
sensitivities. The susceptibility is the response to a uniform field;
the spin correlation is local.

| $T/D$ | $S_{\rm imp}$ | $T\chi_{\rm imp}$ | $\langle\mathbf S_1\cdot\mathbf S_2\rangle$ |
|---:|---:|---:|---:|
| $10^{-2}$ | 1.3061 ± 0.0691 | 0.4278 ± 0.0041 | 0.13733 ± 0.00407 |
| $10^{-4}$ | 0.7688 ± 0.0101 | 0.2675 ± 0.0097 | 0.14602 ± 0.00131 |
| $10^{-4.5}$ | 0.7146 ± 0.0118 | 0.2333 ± 0.0133 | 0.14588 ± 0.00133 |
| $10^{-6}$ | 0.4711 ± 0.1136 | 0.1058 ± 0.0369 | 0.14579 ± 0.00135 |
| $10^{-8}$ | 0.0124 ± 0.0153 | 0.00207 ± 0.00240 | 0.14578 ± 0.00135 |

On cooling, the entropy and Curie product pass near the spin-$`1/2`$
values $\ln 2$ and $1/4$ before falling towards zero. The four series
resolve this second drop, but not a precise second Kondo temperature.
Positive Hund alignment persists as the residual moment is screened.
Neither thermodynamic residual is resolved at the two lowest temperatures.

The [independent CT-HYB calculation](../CTHYB.md) checks the spin
correlation at $T/D=10^{-2}$ and $10^{-2.5}$. The differences from NRG
are 1.64 and 0.53 Monte Carlo standard errors, respectively. Use
`python -m packe verify hund-002 --triqs` to check the [32 replicas](cthyb.json).

## Calculation

The [driver](../../packe/multiorbital.py) uses NRG Ljubljana with `ISO`
and full `dsyevr` diagonalization. Both chains grow together. The
impurity hoppings are $\sqrt{2D\Gamma_a/\pi}$; both impurity orbitals
have the same isospin sign, opposite to their respective first bath
sites. We check the seed entropy, spin variance and
`local/spin_dot` $=\langle\mathbf S_1\cdot\mathbf S_2\rangle$ against
a direct 256-state trace on the impurity plus the two first bath orbitals.
The maximum discrepancy is $8.88\times10^{-16}$ across all 32 runs.

Use the [matched-shell prescription](../CHAINS.md), subtracting two
untruncated hosts at each temperature and twist for `thermo/S_imp` and
`thermo/Tchi_imp`. `native/<series>/<twist>/spin_dot` needs no subtraction.
The primary mesh uses $\Lambda=10^{1/2}$, 1100 multiplets and target
$\bar\beta=2.3$. Change one setting at a time: $\Lambda=10^{1/3}$,
850 multiplets or $\bar\beta=2.0$. All four series have eight twists.
Shell parity oscillations partially cancel in the means of opposite
parities. The pointwise uncertainty includes the largest spread of
those pair means and the three shifts of the eight-twist mean.

At $T/D=10^{-8}$ the primary single-twist entropies range from
$-0.677$ to $0.714$. The four pair means range from 0.0102 to 0.0185.
The finer mesh gives an average of 0.0192, reduced retention 0.0106 and
the other shell window 0.0119. Do not use a single twist as the
continuum entropy or infer a low-temperature slope from this tail.

## Reproduction

Use `id=hund-002` in the [reproduction commands](../CHAINS.md#reproduction).
For `python -m packe compare hund-002 table.dat --atol 1e-8`, supply
`T S_imp Tchi_imp` or `T S_imp Tchi_imp spin_dot` at
$T/D=10^{-j/2}$, $j=1,\ldots,16$, in descending temperature order.
