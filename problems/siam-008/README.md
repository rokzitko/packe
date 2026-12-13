# siam-008 · Wide-band Bethe-ansatz check

Revision 1 · Candidate · [Parameters](problem.yaml) · [Data](reference.h5) · [Checks](validation.json)

Use the [symmetric Anderson Hamiltonian and uniform susceptibility](../siam-002/#physical-problem).
Keep $U/\Gamma=10$, $\epsilon_d=-U/2$ and $h=0$. Reduce $\Gamma/D$ by
decades at fixed $T/\Gamma$. The first band is identical to `siam-002`.
This separates finite bandwidth and finite temperature from the numerical
errors of NRG Ljubljana.

## Exact limit

In the infinite flat band at zero temperature use the
[Zlatić–Horvatić series](https://doi.org/10.1103/PhysRevB.28.6904)
for the [Bethe-ansatz solution](https://doi.org/10.1051/jphys:019850046090145900).
With $x=U/(\pi\Gamma)$ and $C_0=C_1=1$,

$$
\begin{aligned}
C_n&=(2n-1)C_{n-1}-(\pi/2)^2 C_{n-2},\qquad n\ge2,\\
\Gamma\chi_{\rm imp}&=\frac{1}{2\pi}\sum_{n\ge0}C_n x^n
 =4.854300483135817,\\
\Gamma\lim_{T\to0}\frac{S_{\rm imp}}{T}
 &=\frac{2\pi}{3}\sum_{m\ge0} C_{2m}x^{2m}=32.0082759996312 .
\end{aligned}
$$

The second limit equals $\Gamma$ times the linear specific-heat coefficient.
The magnetic field couples to $-S_z$ with $g\mu_B=1$. At $U=0$ the two
numbers reduce to $1/(2\pi)$ and $2\pi/3$. The [implementation](../../packe/bethe.py)
recurses backwards for $C_n/C_{n-1}$, starting with a zero ratio beyond
120 or 240 terms at 40 or 80 digits. Forward recursion in ordinary precision
excites a growing solution. Both evaluations must agree to $10^{-30}$ and
give identical binary64 values; the reported precision estimates include
one ulp. A separate high-precision forward sum checks the normalization.

## Approach to the limit

These are **finite-band results** at $T/\Gamma=10^{-3.5}$, with numerical
sensitivities. The deviations in the first row exceed the NRG sensitivities
because the reference limit has different physical scales.

| $\Gamma/D$ | $\Gamma\chi_{\rm imp}$ | $\Gamma S_{\rm imp}/T$ |
|---:|---:|---:|
| 0.01 | 4.93387 ± 0.00186 | 32.5226 ± 0.0127 |
| 0.001 | 4.86111 ± 0.00092 | 32.0453 ± 0.0068 |
| 0.0001 | 4.85393 ± 0.00087 | 31.9983 ± 0.0073 |

As a diagnostic, extrapolate linearly in $(T/\Gamma)^2$ (leading
Fermi-liquid correction), then linearly in $\Gamma/D$ (empirical).
Each step uses $(10Q_{\rm smaller}-Q_{\rm larger})/9$ on adjacent points.
Use the coldest and widest-band pairs. Sum the absolute propagation of
the four numerical sensitivities and the two changes from shifting one
fit window at a time. This gives **4.85435 ± 0.00256** and
**32.0073 ± 0.0303**, consistent with both exact limits. Residuals from
the exact limits are smaller than those sensitivities. The fits do not
establish that precision for a different model or a single finite band.

## Reproduction

Use `id=siam-008` in the [matched-shell commands](../CHAINS.md#reproduction).
Use `ISO`, target $\bar\beta=1.6$, 900 multiplets at $\Lambda=10^{1/3}$,
900 at $10^{1/2}$ and 620 at $10^{1/3}$. The 72 calculations use eight
twists per band and series. `native` is indexed first by band, starting
at zero. `thermo/Gamma_chi` and `thermo/Gamma_S_over_T` are $3\times4$
arrays with rows in decreasing `bath/Gamma` and columns at
$T/\Gamma=10^{-j/2}$ for $j=4,5,6,7$. `bethe` gives the exact limits.
The $2\times2$ arrays under `diagnostics` use the two adjacent band pairs
as rows and the temperature pairs $(5,6),(6,7)$ as columns.

Dividing the host-subtracted entropy by $T/\Gamma$ amplifies roundoff
in the free-chain trace. Verification compares the primary mean, both
alternate means and the twist spread separately with the native reduction
to absolute tolerance $10^{-12}$. It checks the sensitivity sum in both
sets of curves to four ulps of the largest primary value, then repeats
the extrapolation from the verified archived curves.

For `python -m packe compare siam-008 table.dat --atol 1e-8`, supply
`Gamma T_over_Gamma Gamma_chi Gamma_S_over_T` in row-major order.
