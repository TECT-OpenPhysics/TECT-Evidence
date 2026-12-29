# EV-MA-011 | When does the quartic correction buy more time?

29 December 2026 · E1 · Conditional comparison of two finite lower bounds

Use the standing sheet of [EV-MA-009](../EV-MA-009/README.md) and the correction of [EV-MA-010](../EV-MA-010/README.md). The periodic side is 16, the cutoffs are 15 and 30, charge is $11008/27$, and mean index momenta are $(0,43/432,43/432)$. Keep original EXCH time. The norm $u$ is the real mean Fourier norm of the perturbation after weighted phase and axial position are aligned. All radii are about the exact sheet.

## Result

Fix the same tolerance $R=10^{-23}$ for both controls. For initial size $0<\epsilon<(7/11000)R$ there is a single crossing

$$
 3.254964278526\,10^{-30}<\epsilon_*<3.254964278527\,10^{-30}.
$$

The fourth-degree control gives a longer guaranteed time below this crossing. The cubic one gives a longer guarantee above it in the stated range. This is a crossover of estimates. Neither is a measured exit time or a physical stability boundary.

## Inputs and arithmetic

The calculation assumes the signed cubic margin $10^{-9}$ and the certified quartic slack $54\,10^{-18}$ from the underlying interval comparison, before the latter was rounded down to $10^{-17}$. It uses linear propagation norm at most $11/2$ on the reduced space, quadratic bounds $1/200$ and $12000$, and the chart and Taylor estimates below. These finite inputs are conditional. The stationary solve, matrix inequalities and frequency scans are outside the public replay.

For the sheet profile $F(x)$ assume $|F|\ge0.58|\cos x|$, $|F|<0.64$ and physical gradient at most $0.45$ including the transverse carrier. For $d=(|F|^2+10^{-12})^{1/2}$ this gives axial means of $1/d$ and $1/d^2$ bounded respectively by 26 and $2\,10^6$. The current expansion uses $L=1-2z-z^2$ and the coefficients of

$$
 (1+z)^4 (a_0+4b_0/L+4c_0/L^2)
$$

with $(a_0,b_0,c_0)=(0.018,0.0075,0.009375)/4$ as upper bounds. Two factors are estimated in mean square. For degree 3 multiply this coefficient by $2\cdot164\cdot173$. For degree $j\ge4$ the factor is $2\cdot13\cdot173^{j-2}10^{6(j-3)}$. The script adds the local potential terms and bounds the gradient tail using the series at $z=1/4$. The normalized angle row bound is 2.26 and the implicit level correction costs at most $34u^2$.

A frequency inverse on a separated degree-$j$ polynomial costs at most $(5/3)(11/2)^j$ divided by the margin. This follows by integrating along the linear flow with the real kernel for the multiplier $i g(s)$, where $g(s)=s$ on $[-1,1]$ and $1/s$ elsewhere. Its inverse Fourier transform has integrable norm at most $\sqrt{8/3}$ by Cauchy-Schwarz and Plancherel. The zero-weight quartic part uses two cubic inverses only.

With the resulting bounds on corrections and remainders, write $a=0.0049$, $b=12100$. On the common ball,

$$
 au^2\le V_j\le bu^2,\qquad
 |\dot V_3|\le C_3u^4,\qquad |\dot V_4|\le C_4u^5,
 \qquad C_3=6.23\,10^{21},\quad C_4=8.12\,10^{47}.
$$

## Same stopping rule

Integrate up to $V_j=aR^2$ starting at most at $b\epsilon^2$. With $X=110\epsilon$ and $Y=0.07R$ the two time guarantees are

$$
 T_3=\frac{a^2}{C_3}(X^{-2}-Y^{-2}),\qquad
 T_4=\frac{2a^{5/2}}{3C_4}(X^{-3}-Y^{-3}).
$$

Their ratio is $d_0(1+t+t^2)/(t+t^2)$ for $t=X/Y$ and $d_0=2C_3/(3RC_4)$. This decreases strictly for positive $t$. The endpoints above come from exact rational sign tests. Alternatively require the same relative tolerance $R=(22000/7)\epsilon$ within the ball. Then $t=1/2$ and the quartic guarantee wins for $\epsilon<(7/9)(7/11000)C_3/C_4$.

## Reproduction and scope

Run `python -I -B checks/lifetimes.py` and `python -B checks/verify.py`. The [expected result](../../../checks/lifetimes.json) represents each constant by an integer and a power of ten. The first two crossing integers are in units of $10^{-42}$. The examples use initial sizes $10^{-30}$ and $10^{-29}$. Expect time ratios about 3.255 and 0.3255. Changing an input bound or the tolerance can move the crossing. No optimality, cutoff uniformity, angle control, infinite-time stability or laboratory interpretation follows.
