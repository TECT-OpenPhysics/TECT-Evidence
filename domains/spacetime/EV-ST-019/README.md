# EV-ST-019 · Resonant motion with opposing momenta

**15 December 2026 · E1 · Conditional implication.** Which part of the argument for [exact returns](../EV-ST-018/README.md) can fail at zero total axial momentum? Here the two components carry opposite momenta and an internal oscillation repeats. The assumptions below specify the response and reconstruction needed to deduce drift. This excerpt does not verify their realization in EXCH.

## Hypotheses

1. Work at fixed charge in original time. Write the total axial momentum as the sum of a central and a side contribution. Suppose their sum vanishes identically. Spatial reflection and time reversal each flip the side momentum. Translation and the two phase symmetries preserve it. The product of the two reversing operations may preserve the orbit.
2. Suppose a family of stationary profiles in a translating, rotating frame has side momentum $p(c)=\sigma c+O(c^3)$ for angular velocity $c$, with $\sigma>0$. The limiting profile has a finite, nonzero side excitation. The ratio of relative side frequency to the frequency of a simple internal oscillation is analytic and even, with $\rho(c)=\rho(0)+q c^2+O(c^4)$ and $q\ne0$.
3. Assume actual periodic continuations in the frame for each sufficiently small nonzero $c$. Their two frequencies vary analytically with speed and oscillation amplitude $a$, evenly in $a$. For nonzero $a$ a shape reading winds once per period even after removing all group motions. A second angle has mean rate equal to the relative side frequency with a periodic correction. Side momentum converges uniformly to $p(c)$ as $a$ tends to zero.
4. Suppose the observed complex spatial moment gains a factor $e^{2ict}$ from translation and is phase invariant. In the moving frame it is periodic and uniformly close to a nonzero constant as $a$ tends to zero at fixed $c$. Use half its continuously lifted argument for position.

## Conditional conclusion and proof

For small positive speed, $\rho'(c)=2qc+O(c^3)$ has constant nonzero sign. Choose speeds $c_0$ tending to zero at which the ratio is rational $m/n$ in lowest terms. By the implicit function theorem the ratio stays exactly $m/n$ on a continuation $c(a)=c_0+O_{c_0}(a^2)$. Over $n$ shape periods the side angle winds $m$ times. Both frequencies are read in the same original time.

At fixed $c_0$, take nonzero $a$ small enough that the side momentum stays positive. Each separate symmetry sends the orbit to negative side momentum. No time shift, translation or phase can restore it. Their product preserves the sign, so the argument permits that combined symmetry. The cancellation of velocity by a separate return is unavailable.

In the moving frame the moment stays in a disk avoiding the origin, so its argument has a bounded periodic lift. In the original frame the displacement equals $c(a)t$ plus the change in half that bounded argument. Its exact mean velocity is $c(a)$. Choose $a$ separately at each $c_0$ so that the absolute correction, the speed change and the initial side momentum change from $p(c_0)$ are each at most $c_0^4$. With $s$ the initial side momentum, inversion gives

$$
\overline v=s/\sigma+O(s^3),\qquad
|\Delta\ell(t)-s t/\sigma|\le C(|s|^3 |t|+|s|^4).
$$

The bound applies for all real times on this sequence. The mean has units of angle per model time. The displacement approximation has vanishing absolute error on times $o(|s|^{-3})$. A reflected branch has the opposite sign. The direction is present in the initial momenta. This is no claim of momentum creation or of drift driven solely by oscillation.

## Checks and limits

In a stationary response calculation with symmetric invertible matrix $L$, set $w=L^{-1}p$ for a vector $p$. Differentiating $Lw=p$ gives $d(p^T w)=2(dp)^T w-w^T(dL)w$. The [symbolic check](../../../checks/counterflow.py) tests the identity on a two-dimensional example and reverts an odd scalar series. An illustrative shape angle $5t$ and side angle $2t$ give common period $2\pi$. The position $ct+A\sin(5t)$ has mean velocity $c$, while a velocity $\cos(5t)$ starts nonzero and has mean zero. These are arithmetic controls.

The [earlier torus](../EV-ST-017/README.md) and reversible return results address other families. For the separate trace test, seven weights 6 and six weights $-7$ sum to zero. Shifting three angles in each block by $\pi/2$ produces a sine of 1. That sign alone cannot establish a nonzero transport coefficient near an unexcited profile. The excerpt supplies no model-specific interval enclosures, existence proof, uniform amplitude threshold, independent verification, empirical test or physical time calibration.

From the repository root, using Python with SymPy, run

    python -B checks/counterflow.py
    python -B checks/verify.py

Expect [counterflow.json](../../../checks/counterflow.json) with inverse slope `1/sigma`, toy windings `[5, 2]`, mean `c`, zero control mean and shifted sine 1. The verifier prints `PASS: EV-ST-019 conditional drift identities match counterflow.json` for this record. See the [research map](../../RESEARCH-MAP.md) and [citation guide](../../../CITATION.md) for edition tracking.
