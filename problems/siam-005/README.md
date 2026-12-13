# siam-005 · Mixed valence

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Use [siam-004](../siam-004/) with $\epsilon_d/D=-0.005$. The bare energy
to empty the dot is now only half the hybridization width. Cooling from
$T/D=0.01$ to $10^{-6}$ changes the mean charge from 0.66880 to 0.55392.
At the last point $\langle n_\uparrow n_\downarrow\rangle=0.02023$;
the empty and singly occupied sectors both retain appreciable weight.
The estimated charge and double-occupation sensitivities there are
0.000035 and 0.000015. In contrast, the last $T\chi_{\mathrm{imp}}$
is smaller than its uncertainty, so it cannot determine a precise
zero-temperature susceptibility.

Use the [same observables and comparison columns](../siam-004/#local-observables)
and the [same four series](../CHAINS.md), with `id=siam-005`.
