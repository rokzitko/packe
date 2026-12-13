# siam-007 · A short Wilson chain

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

The **finite chain itself** is the benchmark. In units $D=1$ use
$\epsilon_d=-0.035$, $U=0.1$, $h=0.001$, $\Gamma=0.01$ and $\beta=10$.
The chemical potential is zero. With both bath onsite energies zero,

$$
H=\epsilon_d n_d+U n_\uparrow n_\downarrow-h(n_\uparrow-n_\downarrow)
+\sum_\sigma (v d^\dagger_\sigma f_{0\sigma}
+t f^\dagger_{0\sigma}f_{1\sigma}+\mathrm{H.c.}).
$$

Take the [Wilson mesh](https://doi.org/10.1103/RevModPhys.47.773) at
$z=1$, $q=1/\Lambda=1/2$. Each positive interval
$[q^{m+1},q^m]$ and its reflection carry weight $(1-q)q^m/2$ per spin,
$m\ge0$. Use the arithmetic midpoint. The integrated hybridization and
the second moment of the normalized discrete band give

$$
v=\sqrt{2\Gamma/\pi},\quad
t^2=\sum_{m=0}^\infty(1-q)q^m[(1+q)q^m/2]^2
=\frac{(1+q)^2}{4(1+q+q^2)} .
$$

Stop after $f_1$ without a discretization correction. `bath/hopping`
gives $(v,t)$. The [reference solver](../../packe/wilson.py) rotates
to energies $\pm t$ with amplitudes $v/\sqrt2$. It stores the hybridization
$\Delta(z)=v^2z/(z^2-t^2)$ and the [star observables](../siam-001/)
for all 64 states and 64 fermionic frequencies. The charge is 0.94436187,
double occupation 0.16515998 and full entropy 1.44278212. The two
working precisions agree to $10^{-30}$ before identical binary64 rounding.
NRG Ljubljana constructs the chain directly from a numerical moment sum
with geometric tail and keeps all states.

With the [pinned build](../CHAINS.md#reproduction):

```sh
python -m packe generate siam-007 --output runs/siam-007.h5
python -m packe verify siam-007 --reference runs/siam-007.h5 --nrg
python -m packe compare siam-007 green.dat --atol 1e-10
```

Give `omega ReG_up ImG_up ReG_down ImG_down` on the full grid or all
32 positive frequencies, in increasing order.
