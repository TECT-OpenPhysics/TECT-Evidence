# EV-MA-004 | Comparing even and odd increments

22 December 2026 · E1 · [Fifth harmonic](../EV-MA-003/README.md) · [Map](../../RESEARCH-MAP.md)

**In both tested pairs, the larger change occurs on entering the odd cutoff.** Compared with the preceding change of the same parity, each new change is smaller. The test covers four steps only.

## Inputs

Keep the periodic box of side 16, charge $11008/27$, both transverse total index momenta equal to that charge, and the original finite EXCH coefficients and time. The rectangular masks have radii $K,2K$. Use a branch locally minimizing total energy at fixed charge and momenta, with mean index momentum $p$, angular multiplier $\nu$, and $d\bar H=\nu\,dp$. For $V=16^3$, $\kappa=\pi/8$ and length momentum $P=V\kappa p$, the total energy curvature is

$$
 C_K=1/(64\pi^2\sigma_K),\qquad \sigma_K=dp/d\nu\vert_0.
$$

The [five input intervals](../../../checks/increments.json) in increasing order from 3 to 7 are reported angular responses. The first two come from [EV-MA-002](../../../checks/cutoffs.json). The third refines the [EV-MA-003 input](../../../checks/fifth.json) for the same root. The last two come from the EV-MA-004 profile calculations. Rounding the slopes too early can obscure the sixth step.

## Conditional result

All signed changes are positive. With $d_K=|C_K-C_{K-1}|$, rational interval arithmetic gives

| Step | Magnitude, approximately | Newly allowed standing frequencies |
|---|---:|---|
| 4 | $5.0091\times10^{-13}$ | Reservoir 8 |
| 5 | $5.6459\times10^{-7}$ | Order 5 and reservoir 10 |
| 6 | $2.2578\times10^{-17}$ | Reservoir 12 |
| 7 | $4.0724\times10^{-9}$ | Order 7 and reservoir 14 |

The intervals separate in the order $d_6<d_4<d_7<d_5$. The second within-pair ratio lies between 180375254.7 and 180375321.8 after propagating the displayed input uncertainty. This compares changes. Both new curvatures are close to $-0.000258$. The ordering does not imply convergence, a law for every odd cutoff, a unique cause, or a calibrated mass.

## Reproduce

Run `python -I -B checks/increments.py` and `python -B checks/verify.py` from the root. The [standalone check](../../../checks/increments.py) also enumerates 44432 and 69028 real directions. It checks the second complex harmonic of $\|F\wedge F'\|^2$ on the synthetic planar polynomial

$$
 F=e_1(-\cos x-3\cos3x+\cos5x)+e_2\cos7x.
$$

The coefficient is $-3$. Removing frequency 12 of the wedge before squaring changes the answer to zero. This is an algebraic control only. It illustrates why the highest frequency matters for a low harmonic.

The reported model-length texture coefficients on the two model profiles are about $5.654\times10^{-10}$ and $5.649\times10^{-10}$. The enclosed profiles, nonvanishing test, equations and full normal stability proof are outside this excerpt. The earlier auxiliary stability weight failed a high-frequency test and was changed for the proof only. A failed branch or readout, inconsistent momentum units or a response outside its interval would require revisiting the comparison. There is no independent observation here.
