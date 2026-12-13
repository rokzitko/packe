# siam-006 · Anderson impurity in a local field

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Add $-h(n_\uparrow-n_\downarrow)$ with $h/D=0.001$ to the
[symmetric continuum problem](../siam-002/#physical-problem). The bath
remains unpolarized in the absence of the impurity. The local Zeeman
splitting is $2h$; the `MAGFIELDEPS` parameter is $B=-2h$. Combined
spin reversal and particle-hole symmetry fixes $\langle n_d\rangle=1$.
The local spin `local/Sz` is half the occupation difference. It rises
from 0.03649 at $T/D=0.01$ to 0.34188 at $10^{-6}$ (estimated error
0.000056). The latter point does not resolve the small host-subtracted
entropy or $T\chi_{\mathrm{imp}}$ within the estimated errors.

Use the [matched-shell procedure](../CHAINS.md) in `QSZ`. Retain
1600 states (1200 for `fewer`), with target $\bar\beta=1.8$ (2.2 for
`window`). The native `local` columns are `n_d,n_d_down,n_d_ud,n_d_up`.
The uniform susceptibility uses the **connected** spin variance at
each twist; it is not the derivative of the local spin with respect to $h$.

Use `id=siam-006` in the [reproduction commands](../CHAINS.md#reproduction).
Supply `T S_imp Tchi_imp` or `T S_imp Tchi_imp n_d double Sz` on all
twelve temperatures in decreasing order to `python -m packe compare`.
