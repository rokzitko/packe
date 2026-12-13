# siam-004 · Asymmetric Anderson impurity

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Use the [flat-band Hamiltonian](../siam-002/#physical-problem) with
$U/D=0.1$, $\Gamma/D=0.01$ per spin, but $\epsilon_d/D=-0.035$.
The field vanishes. Charge fluctuations towards the empty state are
favoured over those towards the doubly occupied state. At $T/D=0.01$
the entropy is 0.78356 and $T\chi_{\mathrm{imp}}=0.17475$; at $10^{-6}$
these fall to 0.002296 and 0.000348. The moment is screened.

## Local observables

The [shell calculation](../CHAINS.md) uses `QS` and the default four
series. The native `local` columns are `n_d,n_d_ud`. At each selected shell
we take the thermal trace of the propagated number and double-occupation
operators, without host subtraction. The impurity charge `local/n_d`
includes both spins; `local/double` is $\langle n_\uparrow n_\downarrow\rangle$.
At $T/D=10^{-6}$ these are 0.930719 and 0.054175, with estimated
absolute sensitivities 0.000011 and 0.000032. Shell traces share the
truncation and operator-projection errors of the underlying NRG.

Use `id=siam-004` in the [reproduction commands](../CHAINS.md#reproduction).
Compare a table with all twelve temperatures, highest first, using
`python -m packe compare siam-004 table.dat --atol 1e-8`. The columns are
`T S_imp Tchi_imp`, optionally followed by `n_d double`.
