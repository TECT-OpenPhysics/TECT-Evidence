# EV-ST-023 · Can two local counters keep gaining on each other?

**Conditional result · E1 · 15 December 2026.** If a finite spatial signal has only simple temporal zeros along a whole connecting segment, the count difference of two identical local counters stays bounded for arbitrarily long observations. The argument needs no common period. It explains a condition that must fail for the unequal counts in the [two-clock comparison](../EV-ST-022/README.md).

## Tracking and event rule

Use a real signal $f(x,t)$, twice continuously differentiable on $[0,\pi/4]\times[0,T]$. At a moving structure use $f(x,t)=J(x+\ell(t),t)$ for a smooth common translation. Its time derivative includes $\dot\ell J_x$. At each time assume spatial trigonometric degree at most 12. For example the product $J=\operatorname{Im}(\bar\chi\,\Psi^T\Psi)$ has this bound when the two fields have axial degrees at most 6 and 3 respectively. A translation preserves the bound.

Count each negative-to-positive simple zero on $(0,T]$. Denote the left and right counts by $N_O,N_I$. Following the same events across positions is one sufficient test for matching a transition. Merely placing equal detectors at the endpoints does not ensure this test passes.

## Proof

For a fixed $\lambda>0$ with units of inverse time let $Z=f_t+i\lambda f$. Assume it never vanishes on the boundary of the rectangle, with position increasing rightward and time upward. On a vertical edge the lifted argument crosses a multiple of $2\pi$ precisely at an upward zero, with positive derivative $\lambda$. The increment in the floor of the argument divided by $2\pi$ counts those events, including a tick exactly at the final time.

On an end cut at time $s$, lift $a_s=\arg Z/(2\pi)$ continuously across the segment. Set $h_s=\lfloor a_s(I)\rfloor-\lfloor a_s(O)\rfloor$. The difference is independent of the lift. Let $D$ be the counterclockwise boundary winding around zero. Summing the four floor differences starting along the bottom gives

$$
D=h_0+N_I-h_T-N_O .
$$

If $f$ is identically zero on a cut, $Z$ is real with fixed sign there and $h_s=0$. Otherwise there are at most 24 spatial zeros on that cut. Multiplication by $e^{12ix}$ reduces the root count to an ordinary polynomial of degree at most 24 in $e^{ix}$. A floor difference of magnitude $m>0$ requires the lift to attain at least $2m-1$ different half-integer levels. Each gives a distinct zero of $f$, so $|h_s|\le12$.

**Regular segment.** If $f$ and $f_t$ never vanish together anywhere, the boundary contracts in the nonzero plane and $D=0$. Hence the count difference is at most 24, or 12 if the entire initial segment is at a common zero. For a polynomial of degree at most six in $\cos(2x)$ the corresponding bounds are 6 and 3 by monotonicity of the spatial coordinate. If the counters start together and every gap is at most $G$, a count bound $B$ implies an absolute arrival lag at most $BG$. At the earlier arrival at most $B$ further events are needed at the other site. A count bound on its own permits long waits.

**Defects.** A regular joint zero has local index $\operatorname{sign}(-\lambda f_x f_{tt})$ by the Jacobian. On a periodic cylinder the boundary winding equals the difference in counts per period, since the end cuts are identified. Unequal periodic counts force a joint zero. Its presence alone does not force unequal counts.

## Controls and limits

- The synchronized bound of 12 is attained in the general signal class. Take $f=t\prod_{j=1}^{24}[(1+j/100-t)\cos(x/2)-\sin(x/2)]$. The even number of factors gives integer harmonics of degree at most 12. After the common start the roots are $1+j/100-\tan(x/2)$, all simple. By time 0.9 the right detector has completed 12 upward crossings, the left none.
- For $f=(t-1)^2\pm(\sin(x)/\sin(\pi/4)-1/2)$ on $0\le t\le2$, one sign creates an upward event and the other removes one.
- The strongest spectral line alone does not certify the count. In $\sin t+b\sin(2t)$ the leading line stays the same from $b=0$ to $3/4$, yet the count per period changes from one to two through a multiple zero at $b=1/2$.
- A separate timing test assumes a normalized sine with value and phase derivative errors below 0.095. A perturbation with amplitude 0.02, coupling at most 0.80 and frequency below 0.40, plus a tail with summed coupling at most 2, amplitudes below 0.0000015 and frequencies below 1.70, costs less than 0.092 in either norm when the main coupling exceeds 0.175 and frequency exceeds 0.40. The remaining error must fit the stated budget. Each upward event lies within 0.1 radians of its main phase. Two such readings of the same synchronized sine have arrival difference below half a model time unit.

These controls are abstract signals. This excerpt omits the model-specific normal modes, existence of nonlinear returns, amplitude thresholds and preparation of any physical clock. It gives no experimental confirmation or universal time law.

## Reproduce this edition

Use this page and the [rational checks](../../../checks/strip.py) at the same Git revision. Run

    python -B checks/strip.py
    python -B checks/verify.py

Compare with [strip.json](../../../checks/strip.json). Expect bounds 24 and 12, a sharp example of 12, opposite fold indices, one versus two events with the same strongest line, and a conditional lag bound of 1/2. The combined verifier checks equality to the stored result. This is an internal arithmetic check.
