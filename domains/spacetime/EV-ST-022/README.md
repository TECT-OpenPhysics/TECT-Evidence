# EV-ST-022 · Two event clocks and a moving structure

**15 December 2026 · E1 · Conditional timing theorem.** Can identical event counters at an inner and an outer site acquire different long-run rates? Yes, if the leading local oscillations differ in frequency. With the same rule one can also reverse the ordering or get zero average separation. The sign alone does not identify a density law.

This excerpt proves the event and tracking estimates. The assumed bands come from a finite-model calculation. The construction of the preparations and proof of their signal bounds are outside this excerpt. There are no laboratory data or physical time conversions here.

## Common event and a failed transfer

Read the point signal $J=\operatorname{Im}(\bar\chi\,\Psi^T\Psi)$ with the same orientation at both sites. Count one tick at every negative-to-positive zero, starting together at time zero. This is a different event from the reservoir threshold in [EV-ST-011](../EV-ST-011/README.md). If the two ranges of $|\chi|$ are disjoint, no one fixed threshold for $|\chi|^2$ works at both. A stationary reading is not a clock.

For analysis only divide each signal by a positive amplitude. Suppose the results are $y_i(t)=\sin(\nu_i t)+e_i(t)$ with $y_i(0)=0$, $\nu_i>0.38$, $|e_i|\le d$ and $|e_i'|\le d\nu_i$. The detector itself needs no frequency or amplitude as input. Choose $w$ with $\sin w>d$ and $\cos w-d>0.59$.

Every increasing zero lies within $w$ radians of an even multiple of $\pi$. Each such window has opposite endpoint signs and positive derivative. Odd windows decrease, and the complement contains no zeros. Consequently the inside-minus-outside time at matching index $n$ satisfies

$$
\left|\Delta_n-2\pi n(1/\nu_I-1/\nu_O)\right|
 \le w(1/\nu_I+1/\nu_O).
$$

The error is uniform in the index. This is the telescoping sum of period differences since synchronization. A difference of tick counts per unit time has the opposite sign.

## Conditional examples

Take each angular frequency within 0.000000011 of its displayed center. In the common row require exactly the same frequency. All times are in model units.

| Case | Inside, outside | $d,w$ | Mean lag per tick | Uniform error below | Guaranteed sign from tick |
|---|---|---|---|---|---|
| Late | 0.387259665, 0.392929041 | 0.20, 0.202 | (0.23409, 0.23411) | 1.064 | 5 |
| Early | 0.388556488, 0.386692249 | 0.34, 0.35 | (−0.0780, −0.0779) | 1.843 | 24 |
| Common | 0.387259665, 0.387259665 | 0.34, 0.35 | 0 | 1.843 | none |

In the finite-model constructions different spatial weights of normal modes give the different leading frequencies. The examples use separate preparations. They do not describe three simultaneous behaviors on one trajectory.

## Motion error

For a tracked site and the fixed site where it started, assume raw amplitude at least $0.09r$, spatial signal derivative at most $50r$, and spatial derivative of the partial time derivative at most $25r$. Suppose the maximum angular excursion over the entire interval is $D\le 10^{-5}$ and the tracking rate has magnitude at most $10^{-6}$. The added normalized error and its derivative divided by frequency are at most

$$
50D/0.09,\qquad (25D+50\cdot10^{-6})/(0.09\cdot0.38).
$$

Both are below 0.01. Reserve that much margin in the tracked bounds. For complete matched windows the mean value theorem gives a time error below $2500 D$ per clock when $D>0$, and zero for $D=0$. The estimate applies to each arrival, with no extra factor of $n$. If the structure travels away from a fixed site, this comparison ends at the excursion threshold.

## Replay and limits

Run the following from the repository root using the pinned environment.

    python -B checks/events.py
    python -B checks/verify.py

The [rational check](../../../checks/events.py) uses alternating arctangent bounds for pi, sine and cosine inequalities and the assumed bands. Compare [events.json](../../../checks/events.json). The verifier reports a match for EV-ST-022. The check does not verify the detector's response in the original fields, the full nonlinear dynamics, the global motion bounds or a gravitational redshift. See also [bounded arrival differences](../EV-ST-013/README.md) for a different preparation and event.
