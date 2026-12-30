# EV-MA-019 | Translation fit to the full density

30 December 2026 · Conditional E1 · [Preparation](../EV-MA-016/README.md) · [Window](../EV-MA-017/README.md) · [Single harmonic](../EV-MA-018/README.md) · [Map](../../RESEARCH-MAP.md)

## One translation, with every spatial mode retained

Use the original nonlinear EXCH time, side 16, cutoffs 15 and 30, charge $11008/27$ and normalized momenta $(0,43/432,43/432)$. For the same exact initial family let $u=\kappa X_1$, $\kappa=\pi/8$. Use the entire density $W=\sum_j\|\Psi\wedge\partial_{X_j}\Psi\|^2$ and its standing value $W_*$. Minimize

$$
M(g)=\langle |W-W_*(u-g)|^2\rangle
$$

over translations with no change of amplitude, width or mean. Brackets denote the volume mean. The axial minimizer $\gamma$ is unique modulo $\pi$, or eight length units. Transverse translations of the reference are invisible. Use the continuous representative near zero and the length $\gamma/\kappa$.

Write $\sigma=|s|$, $K_C=10^{120}\exp(10^{27}C)$ and $R_C=10^{-40}K_C^2$. Keep $\theta=(\Omega+s^2\Delta)t$ from EV-MA-017 with the exact frequencies. For each fixed $C>0$, throughout $0<\sigma\le1/(10K_C)$ and $|t|\le C/\sigma^2$,

$$
|\gamma-\beta s^2\cos\theta|\le 2\cdot10^9 R_C\sigma^4,\qquad 0.04082158<\beta<0.04082159 .
$$

The amplitude is between the chart coefficient near 0.00351 and the single-harmonic coefficient near 0.14437. The minimum root mean square lies strictly between $1.2513677\cdot10^{-7}s^2$ and $1.2513693\cdot10^{-7}s^2$ on the entire interval.

## Projection and residual

Expanding the density with the axial field estimate of EV-MA-018 gives $W=W_*+s^2(A+B\cos\theta)+r$, where $\|r\|_2\le R_C\sigma^4$. The static response $A$ is even and the oscillatory response $B$ odd. Set $p=-W_*'$, $n=\|p\|_2$, $\beta=\langle Bp\rangle/n^2$ and $B_\perp=B-\beta p$. In the same mean norm,

$$
\|W-W_*(u-\gamma)-s^2(A+B_\perp\cos\theta)\|_2\le 2R_C\sigma^4 .
$$

Consequently $M(\gamma)$ differs from $s^4(\|A\|_2^2+\|B_\perp\|_2^2\cos^2\theta)$ by at most $4\cdot10^{-6} R_C\sigma^6$. The squared fraction $\beta^2 n^2/\|B\|_2^2$ is between 0.6506420 and 0.6506421. This concerns only the leading oscillatory component. A larger static deformation remains, even at nodes of that oscillation.

For the global test let $d=\|W-W_*\|_2\le10^{-6}s^2$. Every minimizer has $\|W_*(u-\gamma)-W_*\|_2\le2d$. Its second Fourier coefficient bounds $|\gamma|\le3\cdot10^9d$ in the nearest period. On this interval the curvature of $M/2$ differs from $n^2$ by at most $60n(d+n|\gamma|)<n^2/2$. Integrating this estimate from zero to the stationary point gives the translation projection with a quadratic remainder in $d$. Removing that projection leaves the even response and the orthogonal odd response.

## Reproduction and limits

Run `python -I -B checks/fit19.py`, compare [expected output](../../../checks/fit19.json) and run `python -B checks/verify.py`. Exact two-wave tests cover pure translation, orthogonality, mixed motion and disagreement with a single harmonic. Four supplied moment intervals give the fit and the residual bounds by rational arithmetic. The earlier spectral and uniform field estimates are inputs. The public tests do not recompute the standing solution or evolve the fields. Reopen on a lost harmonic, unaccounted mode, failed error estimate or competing minimum within a period. The amplitude threshold is extremely small. The estimate identifies a density fit for one family. Rigid transport, experimental motion and all-time behavior remain unestablished.
