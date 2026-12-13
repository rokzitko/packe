# atom-001 · Symmetric Hubbard atom

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

The three isolated atoms use $E_\star=1$, $k_B=\hbar=g\mu_B=1$,
$\beta E_\star=10$ and the grand-canonical Hamiltonian

$$
H=\epsilon_d n_d+U n_\uparrow n_\downarrow-h(n_\uparrow-n_\downarrow).
$$

Here $U=1$, $\epsilon_d=-1/2$, $h=0$. `levels/energy` and
`levels/probability` use the order empty, up, down, double, with energies
$0,\epsilon_d-h,\epsilon_d+h,2\epsilon_d+U$ and normalized Boltzmann
weights. `thermo` gives the mean energy, free energy, entropy and heat
capacity. The connected responses `spin/chi_static` and `charge/chi_static`
are $\beta$ times the variances of $S_z=(n_\uparrow-n_\downarrow)/2$
and $n_d$. The magnetic response is to a field multiplying $-S_z$.

For $\sigma=\pm1$ set $e_\sigma=\epsilon_d-\sigma h$ and
$p=\langle n_{-\sigma}\rangle$. The two poles and weights per spin
in `spectral` determine the Green function and unshifted self-energy:

$$
G_\sigma(z)=\frac{1-p}{z-e_\sigma}+\frac{p}{z-e_\sigma-U},\qquad
\Sigma_\sigma(z)=Up\frac{z-e_\sigma}{z-e_\sigma-U(1-p)}.
$$

`green` and `self_energy` use $z=i(2j+1)\pi/\beta$, $-50\le j\lt 50$.
At symmetry $\Sigma=U/2+U^2/(4z)$ and the charge is unity. The
double occupation is 0.00334642546 and $E_\star\chi_s=2.48326787$.

## Reproduction

The [analytic trace](../../packe/atom.py) must agree at 40 and 80 digits
to $10^{-30}$ before identical binary64 rounding. Dataset uncertainties
include one ulp at the largest magnitude. The [NRG check](../../packe/nrg.py)
uses untruncated `QSZ` with two inert auxiliary orbitals, checks all 64
levels by sector, subtracts $\ln 16$ from the entropy and adds
$T\ln 16$ to the free energy. It checks the occupations, thermodynamics
and Green function independently.

Use the [Python dependencies](../../README.md#reproduce-the-reference)
and, for `--nrg`, the [pinned binaries](../CHAINS.md#reproduction).

```sh
id=atom-001
python -m packe generate "$id" --output "runs/$id.h5"
python -m packe verify "$id" --reference "runs/$id.h5" --nrg
python -m packe compare "$id" green.dat --atol 1e-10
```

Supply `omega ReG_up ImG_up ReG_down ImG_down` on the full mesh or
its complete positive half, in increasing order.
