# holstein-002 · Hybridized Anderson–Holstein impurity

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

To the [symmetric Anderson Hamiltonian](../siam-002/#physical-problem)
with $U/D=0.1$, $\Gamma/D=0.01$ and $\epsilon_d=-U/2$ add one oscillator,

$$
H_{\rm ph}=\omega_0 b^\dagger b+g(n_d-1)(b+b^\dagger),
\qquad \omega_0/D=0.25,\quad g/D=0.09 .
$$

The host contains only the electronic band. At zero field and chemical
potential, a particle-hole transformation combined with $b\mapsto-b$
fixes $\langle n_d\rangle=1$. The isolated-dot charging energy would
be $U-2g^2/\omega_0=0.0352D$; the calculation keeps the retarded
interaction through the explicit oscillator.

At $T/D=10^{-6}$ the double occupation `local/double` is 0.161311,
`local/n_ph` is $\langle b^\dagger b\rangle=0.028130$, and
`local/charge_displacement` is $\langle(n_d-1)(b+b^\dagger)\rangle=-0.187054$.
The estimated absolute errors are 0.000046, 0.000014 and 0.000079.
The displacement correlates negatively with charge for positive $g$.

The [calculation](../../packe/vibronic.py) uses the four
[matched-shell series](../CHAINS.md) with $0\le n_{\rm ph}\le24$
in the bare basis. A fifth repeats the primary series at cutoff 16.
The largest change in phonon number between cutoffs is $1.82\times10^{-5}$.
The highest temperature $T/D=10^{-1/2}$ is much more sensitive to the
shell and retention choices: the combined estimates reach 0.0885 in
phonon number and 0.120 in entropy. Use that point only as a coarse check.
The native `local` columns are `displq,n_d,n_d_ud,nph`; the independent
seed ED checks all four at each cutoff.

Use `id=holstein-002` in the [reproduction commands](../CHAINS.md#reproduction).
For `python -m packe compare holstein-002 table.dat --atol 1e-8`, supply
`T S_imp Tchi_imp` or `T S_imp Tchi_imp double n_ph charge_displacement`
on the full descending temperature grid.
