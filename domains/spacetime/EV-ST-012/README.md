# Two clocks in the same nonlinear field

**EV-ST-012 · Conditional mathematics · E1 · 2026-12-14**

The same two instruments can start at the same tick, yet give different indicated speeds. We construct two preparations related by translation. They have equal total energy, equal total charge and equal pointwise charge. Each preparation puts **both** instruments in one coupled field.

The [clock rule](../EV-ST-011/README.md) measures an ordered path. We distinguish its short-time speed from the elapsed model time to the next actual crossing. The proof below derives a short-time contrast and a counterexample to an energy-only rule. The last section gives a conditional test for the next crossing. The full variational integration is outside this edition.

## Setting and assumptions

Use the [finite exchange equations](../EV-ST-009/README.md#setting), side 16, $\theta=kx$, $k=\pi/8$, $\alpha=\exp(iq\cdot\theta)$ and $q=(1,1,1)$. Use exact rectangular masks $K,2K$ with fixed integer $K\ge3$. In addition to those equations assume a smooth, translation-invariant order energy with

* scalar dispersion $D(y)=r+Zy+Yy^2$ acting on a mode of squared physical wave number $y$, with $Y>0$ and $Z+6Yk^2\ge0$,
* a constant real symmetric matrix with real unit eigenvector $v$, a smooth local energy in the density and a current energy quadratic in derivatives of phase-neutral Hermitian bilinears, with smooth density-dependent weights.

At constant bilinears the currents vanish. Their linearized gradient annihilates a variation that leaves those bilinears unchanged to first order. Indeed the Hessian there pairs the first variations of the currents.

Take the regular reference plane of EV-ST-011 at an upward tick. Write $r_0=w^2$, $u=s-2r_0>0$, and $B_*=w\exp(i\phi)$ with $0<\phi<\pi/2$. For the signed exchange $J$ and reservoir density $R$ at one point, let $(f,l)$ denote the previously calibrated velocity functions. Assume $f_*>0$ and $l_*<0$ at this tick. Use the detector

$$
R=|\chi|^2,\qquad J=\operatorname{Im}(\bar\chi\Psi^T\Psi),\qquad
G=\frac{f\dot R+l\dot J}{f^2+l^2}.
$$

The integral of $G$ over model time is the integral of the EV-ST-011 one-form. Use the actual projected derivatives off the plane. A global balance does not automatically hold pointwise.

## Match the preparations

Put the two sites at $A=(0,0,0)$ and $B=(8,0,0)$. For a real amplitude $d$ set

$$
h=\sin\theta_1,\quad W=1-a h^2+i d h,\quad
\Psi=\sqrt u\,\alpha v W,\quad\chi=B_*\alpha^2 W^2 .
$$

The maximum component mode indices are 3 and 6. With $m=|W|^2$ choose the small root of

$$
\langle u m+2w^2 m^2\rangle=s .
$$

At $(a,d)=(0,0)$ the derivative of the left side in $a$ is $-2(u+4w^2)\langle h^2\rangle<0$. The implicit solution is even and $a=d^2/2+O(d^4)$. This enforces the original charge exactly. No adjustment of time or coupling is used.

Changing $d$ to $-d$ preserves $m$ at every point. It is a weighted phase transformation pointwise, so all undifferentiated phase-invariant data match. A spatially varying phase can change derivatives. Equality of Hamiltonians follows separately because the sign change is exactly translation by eight along the first axis followed by the constant weighted rotation through $\pi$. Both commute with the flow. They exchange A and B. Thus every signed site contrast below is odd in $d$. At both probes $W=1$, so both instruments start at the reference tick.

Use the derivative density $(Z|\nabla\Psi|^2+Y|\Delta\Psi|^2)/2$ without adding any divergence. The other energy terms agree at A and B. Differentiating $W$ gives

$$
\mathcal E_A-\mathcal E_B
=2u k^2 d[Z+(6+4a)Y k^2].
$$

For small positive $d$ this is positive. The translated preparation reverses it. Charge and energy are conserved separately along both solutions. This is a spatial rearrangement with different phase gradients. The local energy density is a chosen representative of an integral.

## Why the instruments separate

For a sine of index $m$ the two sidebands in the order variation have opposite weights. After removing the carrier their contribution at the first site is

$$
L_m=\frac{D(((1+m)^2+2)k^2)-D(((1-m)^2+2)k^2)}{2}
=2m k^2[Z+(6+2m^2)Yk^2].
$$

At the second site the sign reverses for odd $m$. At first order all neutral bilinears are fixed. The local variations vanish at the two probes. The projected linear modes all survive. The reservoir has no dispersion and the order velocity at A changes by $-i\sqrt u\,\alpha v L_1$ per unit $d$. Consequently, for site differences $\mathcal D=A-B$,

$$
\partial_d\mathcal D\dot R=0,\quad
\partial_d\mathcal D\dot J=-4u\operatorname{Re}(B_*) L_1,\quad
\mathcal D G(0,d)=c_Gd+O(d^3),\quad
c_G=\frac{-4u\operatorname{Re}(B_*) L_1 l_*}{f_*^2+l_*^2}>0 .
$$

The derivatives here are evaluated at $d=0$ and the initial time. In a small compact rectangle of time and amplitude the detector is regular. Bound the mixed time and amplitude derivative of $\mathcal D G$ by $M$ and its third amplitude derivative by $6C$. Oddness and Taylor's theorem give the error bound $|d|(M|t|+Cd^2)$ relative to $c_Gd$. Hence the initial sign persists wherever $M|t|+Cd^2<c_G$ in that rectangle.

## Equal energy density at the probes is insufficient

Replace $h$ by $\sin^3\theta_1$ and use $K\ge7$. The same normalization works. At both sites $W-1$ and its first two derivatives vanish, so both local energy densities agree exactly. Nevertheless the dispersion coefficient becomes

$$
\frac{3L_1-L_3}{4}=-24Yk^4\ne0 .
$$

Thus total charge, total energy, point charge, the specified point energy and the initial readings do not determine the instantaneous speed by a common scalar rule. Fourth spatial derivatives can distinguish these data. This control says nothing about its later returns.

## The first actual return requires more information

Let $T$ be the next reference upward crossing, with one transverse downcrossing in between. For each fixed cutoff, continuity on a compact interval around the cycle and transversality preserve these events at small amplitude. Isolate the crossings by disjoint monotone windows and use the positive threshold gap on their complement. Since both clocks start together, the sensitivity $r_1=\partial_d R_A(T,0)$ at fixed time gives

$$
T_A-T_B=-\frac{2r_1}{f_*}d+O(d^3),\qquad
\frac1{T_A}-\frac1{T_B}=\frac{2r_1}{f_* T^2}d+O(d^3).
$$

Differentiate the crossing equation to obtain the linear terms. Translation cancels the quadratic terms. On any sufficiently small closed amplitude interval with the same isolated crossings, the error for each contrast is bounded by one sixth of its maximum absolute third derivative times $|d|^3$.

If $r_1<0$, the clock initially reading faster arrives later. The initial symbol calculation alone cannot establish this sign. A one-cycle variational calculation is needed, including the current Hessian away from the initial instant. No persistent frequency shift, universal density law, physical seconds or gravitational comparison follows.

## Reproduction

From the same checkout with Python 3.12 and SymPy 1.14, run

~~~sh
python -B checks/sites.py
python -B checks/verify.py
~~~

Compare the [expected algebra](../../../checks/sites.json) and [source](../../../checks/sites.py). The verifier should report a match for the EV-ST-012 site identities. The script checks symbolic consequences of the stated hypotheses, including the differentiated wave, cubic-sine control and conditional return coefficients. It does not evaluate the dynamical sensitivity $r_1$, estimate a laboratory rate or integrate the full model.

[Research map](../../RESEARCH-MAP.md) · [Evidence levels](../../../METHOD.md) · [How to cite](../../../CITATION.md)
