# A clock from two exchange readings

**EV-ST-011 · Conditional mathematics · E1 · 2026-12-14**

Can an oscillator tell us how much time has elapsed without receiving a sequence of time stamps? On the family below two readings trace a closed curve. One directed crossing marks a tick. The path between crossings determines fractions of a period in the original model time. Different energies give different periods.

This public argument uses the [finite exchange equations](../EV-ST-009/README.md#setting) and explicit assumptions about their reduction. The [preceding gradient study](../EV-ST-010/README.md) tested an instantaneous phase rate. This study requires repeated events. Neither identifies an optical transition.

## State, detector and admissible preparations

Let $S=\Psi^T\Psi$ and use the spatial average to define

$$
R=\langle|\chi|^2\rangle,\qquad J=\Im\langle\bar\chi S\rangle .
$$

Both are invariant under a constant weighted phase rotation of the fields. With positive coupling $\epsilon$, the exact global balance is $\dot R=-2\epsilon J$. A tick is $R=r_0$ and $J<0$. The crossing is detected from the state.

Use $\Psi=p\alpha v$, $\chi=b\alpha^2$ with a real unit vector $v$ and a fundamental shell wave $\alpha$. Here each fixed integer $K\ge1$ retains $q$ and $2K$ retains $2q$. No higher harmonics are needed. Assume a smooth finite vector field near these orbits and assume the order energy gradient is a real scalar function of $|p|^2$ times $\Psi$ on this family. The exchange terms are proportional to $\alpha$ and $\alpha^2$ since $v$ is real. All terms in the equations stay in the admitted modes. Write $r=|b|^2$, $u=|p|^2=s-2r$ for fixed positive $s$, and $\phi=\arg b-2\arg p$. Assume the reduced Hamiltonian density, up to a constant at fixed charge, has the form

$$
E=A(r)-B(r)\cos\phi,\qquad B(r)=\epsilon(s-2r)\sqrt r,\qquad
\dot r=2B\sin\phi,\quad \dot\phi=-2\partial_r E.
$$

Here $A$ is cubic. Work on a regular component with $0<r<s/2$ and $\cos\phi>0$. Let $r_0$ be an interior minimum of $A-B$, $E_*=(A-B)(r_0)$ and $h=E-E_*$. Center $x=r-r_0$ and write

$$
D(x)=A(r_0+x)-E_*,\qquad C(x)=\frac{D(x)^2-B(r_0+x)^2}{x^2}.
$$

The numerator vanishes to at least second order. The following closed intervals on the ascending coefficients are explicit hypotheses for the numerical bounds.

| Index | D | C |
|---|---|---|
| 0 | [0.00030, 0.00034] | [0.057, 0.059] |
| 1 | [0.233, 0.235] | [0.197, 0.202] |
| 2 | [0.460, 0.462] | [−0.81, −0.79] |
| 3 | [−2.2, 2.2] | [−2, 2] |
| 4 | 0 | [−5, 5] |

Assume $|x|\le0.0006$ lies in the physical density interval and $A(r)-E>0$ there for $0<h\le10^{-6}$. The public certificate starts with these hypotheses. It does not check the parameters of an underlying field theory.

## An oriented return

Put $F_E=B^2-(A-E)^2=-x^2C+2hD-h^2$. Then $\dot r^2=4F_E$. At the center $F_E=h(2D(0)-h)>0$. At $x=\pm0.0006$, $C>0.044$ and $|D|<0.000482$, giving negative values of $F_E$. On the complex circle $|x|=0.05$ we have $|C|>0.044$ and $|D|<0.014$ by the coefficient bounds. Even for complex $|h|\le0.002$, $|2hD-h^2|<|x^2C|$. The constant term of $C$ dominates the rest throughout the disk. Rouché's theorem therefore counts precisely two roots. For real positive $h$ in the band these are the two simple physical turning points $r_-,r_+$ around $r_0$.

Since $\bar b p^2=u\sqrt r\exp(-i\phi)$, the two branches $J=\pm\sqrt{F_E}/\epsilon$ join smoothly. At the turns $\ddot r=2F'_E\ne0$ by the equations. Each complete circuit crosses the tick once. A preparation at the tick has $\cos\phi=1-h/D(0)$ and positive sine. Each branch takes half the following time. The full period is

$$
T(h)=\int_{r_-}^{r_+}\frac{dr}{\sqrt{F_E(r)}} .
$$

## Read elapsed time

Set $X=\sqrt{Ru^2-J^2}$ with $u=s-2R$. On the chosen chart $X=u\sqrt R\cos\phi$. Thus the two readings give $E=A(R)-\epsilon X$. Form

$$
f=-2\epsilon J,\qquad l=2A'(R)X-\epsilon u(u-4R),\qquad
\omega=\frac{f\,dR+l\,dJ}{f^2+l^2}.
$$

The equations give $(\dot R,\dot J)=(f,l)$ and $l=-F'_E(R)/\epsilon$ with energy held fixed. These two velocities never vanish together on the regular oval. Integrating the one-form along the ordered detector path recovers elapsed canonical time since its value on the velocity is one. If the history is compressed to a dial, the arc from the last tick gives the time within a cycle. The number of whole cycles must be retained separately. Endpoints alone cannot distinguish one return from several.

For any fixed finite number of periods and finite cutoff, sufficiently small full-state perturbations at the same charge preserve the tick count when endpoints are away from crossings. Use narrow windows with a strictly positive lower bound on the absolute crossing speed and a positive threshold gap elsewhere. Continuous dependence of the finite smooth flow and its measured velocity preserves those bounds up to a small loss. No off-family stability for arbitrarily long times follows.

## Period dependence

On the circle above, choose the square root continued from $x\sqrt C$ at $h=0$. Deforming the contour to the cut between the real roots gives $T=(2i)^{-1}\oint dx/\sqrt{-F_E}$. Indeed the two banks have opposite square roots, and the sign follows by continuing the positive branch from the right of the cut. The lower bound $|-F_E|>0.00005$ on the contour bounds the integral in modulus by $\pi(0.05)/\sqrt{0.00005}$. This extends the period analytically with $|T|<23$ on $|h|\le0.002$. Let $c_i,d_i$ denote coefficients of $C,D$. Expanding at zero and taking the residue gives

$$
T(0)=\frac{\pi}{\sqrt{c_0}},\qquad
T'(0)=\frac{\pi}{c_0^{3/2}}\left(d_2-\frac{3(d_1c_1+d_0c_2)}{2c_0}+
\frac{15d_0c_1^2}{8c_0^2}\right).
$$

With $z=|h|/0.002$, Cauchy's coefficient bound makes the derivative remainder at most $23(2z-z^2)/(0.002(1-z)^2)<12$ in the stated band. The [rational interval calculation](../../../checks/period.py) yields $12<T(h)<14$ and $-220<T'(h)<-120$ there. The value at zero is a limit. The locked state itself supplies no ticks.

Returning to the tick restores both amplitudes in modulus and restores the relative phase. The full state therefore differs only by a weighted global phase. All invariant state readings repeat. A single-valued invariant circle reading with fixed speed $\nu$ on the entire open band would require $\nu T(h)/(2\pi)$ to be an integer for every $h$. Continuity makes that integer constant. The strict derivative bound forces $\nu=0$. This restriction permits calibration separately by energy. It excludes a universal nonzero speed of this kind.

## Verification and physical limits

Run from this checkout with Python 3.12.

~~~sh
python -B checks/period.py
python -B checks/verify.py
~~~

The first program uses the standard library to bound the polynomial, period and derivative. Compare [expected output](../../../checks/period.json). The second command requires the packages listed at the repository root. It should report that the EV-ST-011 coefficient bounds match. The optional data check belongs to EV-ST-010.

The checks cover arithmetic consequences of the stated box. The reduction and analytic steps require mathematical review. No external time unit is fixed. Assigning twice as many seconds to the same model interval changes none of these dimensionless readings. The family gives identical signals at all sites. It supplies no gravitational clock comparison, physical detector, noise certification or independent observation.

[Research map](../../RESEARCH-MAP.md) · [Evidence levels](../../../METHOD.md) · [How to cite](../../../CITATION.md)
