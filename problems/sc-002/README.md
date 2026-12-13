# sc-002 · Singlet–doublet transition in a BCS band

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Use the [symmetric Anderson impurity](../siam-002/#physical-problem) with
$U/D=0.1$, $\epsilon_d=-U/2$, $\Gamma/D=0.01$, $h=0$ and $\mu=0$.
The normal band has a flat density of states $1/(2D)$ per spin between
$-D$ and $D$. Pair time-reversed orbitals with the real term

$$
H_\Delta=\Delta\sum_k
(c^\dagger_{k\uparrow}c^\dagger_{-k\downarrow}
+c_{-k\downarrow}c_{k\uparrow}).
$$

Here $\epsilon_k=\epsilon_{-k}$ and $\Gamma=\pi V^2/(2D)$ is the
**normal-state** width. The bath has a hard gap of half-width $\Delta$.
At zero temperature the screened singlet at small gap gives way to a
spin doublet. The signed splitting $Q=E_D-E_S$ is positive on the singlet
side. Its absolute value is the lowest excitation between these sectors.

## Crossing

| $\Delta/D$ | $10^6 Q/D$ | $10^6 u(Q)/D$ | Ground state |
|---:|---:|---:|---|
| 0.000750 | 26.378 | 0.254 | singlet |
| 0.000833 | 0.462 | 0.270 | singlet |
| 0.000834 | 0.137 | 0.270 | unresolved |
| 0.000835 | −0.188 | 0.270 | unresolved |
| 0.000836 | −0.513 | 0.270 | doublet |
| 0.000850 | −5.094 | 0.272 | doublet |

We bracket the transition by $0.000833\lt\Delta_c/D\lt 0.000836$ on the
tested grids. Each endpoint requires the same sign in all 24 calculations
and a primary mean larger in magnitude than its estimated uncertainty.
Individual twists have opposite ground states at the two interior points.
The bracket does not include an estimate of bias common to the meshes.

## Calculation

The [driver](../../packe/transitions.py) uses NRG Ljubljana with `SPSU2`.
The normal Wilson transformation is real and preserves the uniform pairing
term. Use the normal hoppings, $\Delta$ on every bath site, zero anomalous
hopping and impurity hopping $\sqrt{2D\Gamma/\pi}$. At each iteration
convert the lowest energies of the two spin sectors to physical units
before subtraction. Check the first splitting against independent parity
blocks of the 16-state impurity plus first bath orbital.

Use the [eight twists](../CHAINS.md) and 600 retained multiplets at
$\Lambda=10^{1/3}$, $N_{\max}=37$. The other series use
$\Lambda=10^{1/2}$, $N_{\max}=25$ or reduce retention to 400 on the
primary mesh. Sum absolute shifts of the two alternate means, the largest
primary single-twist deviation from the mean and the maximum drift from
the final value over the last five iterations. The last term is below
$3\times10^{-14}D$. These are ground-state level flows; the temperature
schedule only sets chain lengths. Repeating 26 primary runs with QR
instead of divide-and-conquer changed the final excitation by less than
$1.4\times10^{-15}D$.

`bath/Delta`, `levels/gap` and `levels/excitation` give $\Delta,Q,|Q|$
in units of $D$. The two columns of `native/<series>/<twist>/<index>/sectors`
are the singlet and doublet energies relative to the shell ground state;
the gap index starts at zero. Use `id=sc-002` in the
[reproduction commands](../CHAINS.md#reproduction). Compare all 13
increasing gaps with `python -m packe compare sc-002 table.dat --atol 1e-8`
using columns `Delta E_doublet_minus_E_singlet`.
