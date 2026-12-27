# EV-MA-006 | When sharing one high mode changes the sign

28 December 2026 · Conditional E1 · [Earlier construction](../EV-MA-005/README.md) · [Map](../../RESEARCH-MAP.md)

**At K = 8 the least cost exceeds the low gain by about 86%. At K = 14 it exceeds the gain by about 0.00834%. At K = 15 it falls short by about 7.14%.** This is the first reversal in the tested integer range 6 through 15 for these particular low lines and compensators. The extended scan after K = 8 is exploratory.

## Inputs and scope

Use the same regularized finite EXCH Hamiltonian, canonical time, periodic side 16, total charge 11008/27, mean index momenta $(0,43/432,43/432)$ and Fourier radii $K,2K$. Each new stationary profile is matched directly to the embedded K = 7 profile by a mean field distance below $3\cdot10^{-8}$. This excerpt assumes stationarity, the spectral structure and the supplied outward input intervals. The stationary solver and interval matrix calculations are not part of this public reproduction.

Write $E=\bar H-\mu\bar Q$ using volume means. Assume one negative complex line in each odd order sine pair with stripped offsets $(-2,-2),(-2,0),(0,-2)$. For unit norm on each line let the bare second derivative of $E$ be $-g_i$ and the squared norm on the representative minus the opposite side be $s_i>0$. Axis interchange identifies $g_2=g_3=g$ and $s_2=s_3=s$. For squared low amplitudes $a_i$ put $S_i=s_i a_i$. The low gain is $g_1a_1+g(a_2+a_3)$.

## The least cost

The pure reservoir labels $(0,2K,2K),(0,2K,2),(0,2,2K)$ have a common positive Hessian price $h_0=1-2\mu+2\langle G^2\rangle$ for the stripped standing reservoir $G$. Distinct unordered transverse pairs exclude all mixed second derivatives between these modes and the low blocks. With $L=2K-2$, exact transverse balance for the squared high amplitudes reads

$$
 x_1+x_2=2(S_1+S_2)/L,\qquad x_1+x_3=2(S_1+S_3)/L.
$$

Set $x_1$ to the smaller right side. The least cost is $2h_0(S_1+\max(S_2,S_3))/L$. For fixed $a_2+a_3$ this is smallest when $a_2=a_3$. The cost/gain ratio then lies between the two pure ratios, weighted by their shares of the gain. Its sharp minimum is

$$
 R_K=\min\left\{2h_0s_1/(Lg_1),\ h_0s/(Lg)\right\}.
$$

The second term wins in every tested row. Using a separate high mode for each low direction doubles that term and misses the reversal.

## Exact descending curve at K = 15

Take $a_1=0$, $a_2=a_3=1/2$ and squared weight $s/28$ only on $(0,30,30)$. Let $h$ be this combined perturbation. Axial sine parity makes its axial momentum zero. The two transverse balances give $p_y(h)=p_z(h)=\bar Q(h)$. The sheet and $h$ have disjoint Fourier support. Hence

$$
 U(\tau)=\sqrt{1-\tau^2\bar Q(h)/\bar Q_*}\,U_*+\tau h
$$

preserves charge and all three momenta wherever the radicand is positive. Stationarity and analyticity give

$$
 \Delta\bar H=\tfrac12\tau^2(h_0s/L-g)+O(|\tau|^3).
$$

This coefficient is positive at K = 14 and negative at K = 15. The latter excludes a constrained local energy minimum for that sheet. The curve parameter is not time. This does not prove dynamical instability, a first instability across all modes, an infinite-cutoff law or a physical mass effect.

## Reproduction

Run `python -I -B checks/balance.py` from the public root and compare with [expected intervals](../../../checks/balance.json). The [program](../../../checks/balance.py) starts with outward enclosures for $h_0,g_1,s_1,g,s$ in that order. It uses rational arithmetic on every row and checks the two transverse balances, minimizing branch, separate-mode control and signs. Expect $1.00008338<R_{14}<1.00008339$ and $0.92864885<R_{15}<0.92864886$. The calculation tests consequences of the supplied enclosures. It does not independently certify those inputs.
