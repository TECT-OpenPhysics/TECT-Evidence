# EV-MA-002 · Resolving a small change in energy curvature

21 December 2026 · E1 · Conditional comparison

Can two constrained structures have the same sign of curvature but measurably different mathematical coefficients? The two finite enclosures below separate those possibilities. They have no experimental error model.

## Common conventions and inputs

Use the [EV-MA-001 length and momentum convention](../EV-MA-001/README.md) on the same side-16 torus with the same canonical time, charge 11008/27 and two transverse index momenta equal to that charge. The Fourier masks change from 3 and 6 to 4 and 8. The old profile has a nonzero residual in the newly admitted eighth reservoir mode. Each response uses its own stationary profile.

The input boxes are rounded outward from a finite stationary and stability calculation. The public script accepts them as data. Here s is the derivative of mean axial index momentum with respect to angular velocity at zero, on the corresponding translating branch.

| Response | Lower s | Upper s |
|---|---:|---:|
| K = 3 | -6.13149825073068 | -6.13149825073067 |
| K = 4 | -6.13149826262583 | -6.13149826262582 |
| K = 4 with the last sine tangent frozen | -6.13149826358654 | -6.13149826358653 |

## What can be reproduced here?

Write V for volume and $\kappa=\pi/8$. In total length units, $P=V\kappa p$ and the derivative of total constrained energy with respect to P is angular velocity divided by $\kappa$. Hence the curvature is $C=1/(64\pi^2s)$. The script uses exact rational interval endpoints and two adjacent partial sums in each arctangent of the Machin identity for pi.

Both curvatures are negative. Subtracting the old curvature from the new one gives a positive interval in $[5.009064,5.009073]$ times $10^{-13}$. Its relative size is about 1.94 parts per billion. The input rounding makes this public interval wider than the unrounded calculation.

The third row is an exploratory matrix diagnostic on the new background. If the sine matrix is partitioned as $S=[[D,b],[b^T,c]]$ and the momentum gradient is $(u,v)$, elimination gives

$$s=u^TD^{-1}u+(v-b^TD^{-1}u)^2/(c-b^TD^{-1}b).$$

The restricted input uses the first term alone. Relative to the old curvature the restricted change is positive. Restoring the extra tangent partly offsets it. This intermediate calculation does not describe a third stationary flow.

The grid count is separate from the scalar inputs. For field weights 1 and 2, strip the transverse carriers, pair opposite nonzero offsets, and retain every available row. Sort by cosine or sine and the order field's parity, reversing parity for the reservoir. The count increases from 6452 to 14200 real coordinates. The latter includes 88 axial coordinates and 816 complex blocks away from the axis. Counting a block does not prove positivity.

## Replay and limits

From the same public edition run

    python -I -B checks/cutoffs.py
    python -B checks/verify.py

The [standalone calculation](../../../checks/cutoffs.py) uses the Python standard library. Compare with [expected intervals and counts](../../../checks/cutoffs.json). For the full suite use the root dependencies. Revisit for a lost Fourier partner, wrong length factor, sign error or an invalid input interval.

This excerpt omits the stationary enclosure, harmonic bound, full Hessian and nonlinear proof. It verifies the stated arithmetic and grid inventory only. Two finite cutoffs cannot establish convergence, physical mass or gravity.
