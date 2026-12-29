# EV-MA-010 | Quartic correction for reduced shape

29 December 2026 · E1 · Conditional mathematical result

For the side-16 standing sheet of [EV-MA-009](../EV-MA-009/README.md) use the same finite regularized EXCH flow, radii 15 and 30, charge $11008/27$ and mean index momenta $(0,43/432,43/432)$. Keep the original time and the quadratic part of the shape measurement. Assuming the frequency bounds below, a real autonomous fourth-order correction exists. The local shape estimate extends from times proportional to $\epsilon^{-2}$ to times proportional to $\epsilon^{-3}$. The constants may differ.

## Account for the constraints and the moving frame

Use the notation of [the cubic calculation](../EV-MA-009/README.md). Write $E_j$ for the homogeneous Taylor terms of the rotating energy at the sheet, $J=-\mathrm i$ and $\{f,g\}=Df[J\nabla g]$. The pair of regular constraints gives $w=x+O(\|x\|^2)$ on the two-angle slice, with the adjustment confined to axial rows. The remaining two transverse balances are unchanged. In particular $(p^Tw)^2=p_x(w)^2$ there, with $p_x(w)$ quadratic.

Start with $2(E-E_*)-B+K_3$, where $K_3$ adds $-2a_m m/\omega_m$ for each cubic energy monomial $m$ with nonzero weight sum $a_m$ and signed frequency sum $\omega_m$. These monomials are entirely transverse. The chart velocities are quadratic. The differential of $K_3$ kills both constant symmetry tangents, and the remaining tangent increments are linear. Thus chart motion enters its derivative at order five. The energy and $B$ are invariant under the chart actions.

The cubic cancellation holds before imposing the levels. The entire fourth-order rate is

$$
 F_4=\{E_4,B\}+\{K_3,E_3\}.
$$

Replacing $w$ by $x$ here makes a fifth-order error. The second bracket includes the nonlinear response of the previous correction.

## Zero and nonzero weight

The direct term vanishes at zero total weight. The bracket then involves two fully transverse cubics with $a_m=-a_n\ne0$. Adding both orders gives

$$
 -\frac{2a_m(\omega_m+\omega_n)}{\omega_m\omega_n}\{m,n\}.
$$

At exact resonance this vanishes. Add $2\mathrm i a_m\{m,n\}/(\omega_m\omega_n)$ once per unordered pair. Its linear derivative cancels the expression, using only the cubic bound from EV-MA-009.

At nonzero total weight there can be at most one axial leg by transverse balance. Include the actual reduced axial frequencies. For every remaining term $f$ assume $|\Omega|\ge10^{-17}$ in inverse model time for its signed four-frequency sum. Add $-\mathrm i f/\Omega$ because the linear derivative of $f$ is $-\mathrm i\Omega f$. Conjugates yield a real sum $K_4$. Extend it by projection from the linear slice and average over the finite stabilizer. Its derivative along the chart correction is of order five.

Relative to the previous polynomial the correction is $2E_4-p_x(w)^2+K_4$. Thus the positive local control $V$ is comparable to squared shape distance and $|\dot V|\le C V^{5/2}$. Integrating the derivative of $V^{-3/2}$ gives $O(\epsilon)$ shape for $|t|\le c\epsilon^{-3}$ for sufficiently small initial norm $\epsilon$. No numerical time constant, angle bound, all-time stability, cutoff limit or physical observation follows.

## What is reproducible here

Run `python -I -B checks/quartic.py` for the [inventory and controls](../../../checks/quartic.json) and `python -B checks/verify.py` for comparison. Split a quartet into two pairs, reversing the second. The sums of their offsets agree, their weights differ, and their parity xors match. Permutations and simultaneous reversal reduce the common offset to $0\le x\le35$, $-x\le y\le x$. The script counts 1,283 groups and 29,478,902,728 right pair sums from the Fourier boxes. These are counts, not individual quartets.

The separate interval calculation uses an augmented axial pencil with two auxiliary pairs at $\pm1$, retaining every reduced frequency. It encloses 82,598 centers on a grid of $10^{-18}$ with half-width at most eight units and compares the two sides with widths subtracted. This excerpt takes the resulting separation as input. The stationary solver, interval matrices and full frequency scan are outside the public check. Revisit the result if a sign, sector, inclusion or divisor fails. A zero-containing interval alone would leave the test undecided.
