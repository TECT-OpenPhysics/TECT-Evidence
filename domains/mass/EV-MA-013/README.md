# EV-MA-013 | What the density harmonic measures

29 December 2026 · Conditional E1 · [Preceding time estimate](../EV-MA-012/README.md) · [Evidence map](../../RESEARCH-MAP.md)

## Result

An exact zero axial momentum does not force zero instantaneous velocity of the density pattern. For every twice differentiable admissible family through the standing orbit, the coefficient of the squared preparation parameter in that velocity has ordinary time average zero. Here the Taylor coefficient is taken first, at fixed time. A separate finite-time estimate below controls actual nonlinear motion.

Use the same periodic side 16, cutoffs 15 and 30, charge $11008/27$, normalized momenta $(0,43/432,43/432)$ and original EXCH time as in [EV-MA-011](../EV-MA-011/README.md). Set $\kappa=\pi/8$ and $x=\kappa X_1$. The [texture detector](../EV-MA-004/README.md) uses all modes of the order field,

$$
 W=\sum_j\|\Psi\wedge\partial_{X_j}\Psi\|^2,\quad
 D=\langle W e^{-2ix}\rangle,\quad X=-\arg D/(2\kappa).
$$

One reading is modulo 8 in model length. Follow a continuous lift. The standing value lies between $5.64862615181828$ and $5.64862615181829$ times $10^{-10}$. The weighted wedge density is defined even at zeros of the field. In the previous slice with displacement norm $u\le10^{-23}$ the harmonic changes by less than $0.00061u$ for $u>0$. In particular it stays nonzero. The measured angle $\kappa X$ equals the axial chart angle plus a function of shape bounded in absolute value by $550000u$.

## Two separate checks

Index sectors by $h=2e+s$, with order-field axial parity $e$ and sine bit $s$. Opposite transverse offsets and sector xor 1 are required for a quadratic term in the axial angle rate. The linear part of the measured angle in shape coordinates also sees the axial sector 3. A pair forcing this sector must pass a second test against its signed frequencies. Otherwise a secular oscillation in the second variation could obstruct the ordinary average.

| Sector pair | Pair comparisons | Pair slack | Forced comparisons | Forced slack |
|---|---:|---:|---:|---:|
| 0 and 1 | 1432719 | 1641121 | 108886644 | 5188584577365 |
| 2 and 3 | 1589352 | 713743157 | 120790752 | 7230688125052 |

Slacks are lower bounds in units of $10^{-18}$ after subtracting interval radii. Counts use symmetry classes. The two added axial planes of [EV-MA-010](../EV-MA-010/README.md) both have artificial frequencies $\pm1$. Only their four lines are removed. This uses invariant splitting and one root in each disjoint disk of the lifted pencil, not a tolerance test for physical modes close to one.

Positive pair slack makes the quadratic chart displacement bounded. Positive forced slack bounds the part of the second shape variation seen by the detector. The other quadratic detector term is a bounded product of first variations. Integrating the quadratic velocity coefficient therefore gives a bounded endpoint difference, so its average tends to zero.

## Nonzero instantaneous response

In stripped coordinates write the standing fields as $F,G$ and put $a=(1-s^2/(43/432))^{1/2}$. Use $aF+s e_1$ and $aG+i s\sin x$ with the same transverse carriers. The two new waves together add $s^2$ in normalized charge, and their axial momentum vanishes. At time zero the velocity has quadratic coefficient in $[-1779.9573635302,-1779.9573635301]$ in original model units. Reversing the imaginary reservoir wave reverses this velocity. This coefficient depends on the preparation parameter.

## Nonlinear window and replay

Write $\epsilon=u(0)>0$ and $r=(22000/7)\epsilon\le10^{-23}$. For $|t|\le1.68\,10^{-56}\epsilon^{-3}$ the lifted displacement is less than $3\,10^{-17}$ in model length. In particular on $t=c\epsilon^{-2}$ for any fixed positive $c$ and sufficiently small $\epsilon$, the displacement is $O_c(\epsilon)$. This statement uses the exact equations and its own remainder estimate. The infinite-time average at fixed nonzero amplitude, higher-order drift, absolute pinning and a physical mass interpretation remain open.

Run `python -I -B checks/tracking.py` and `python -B checks/verify.py`. The [arithmetic](../../../checks/tracking.py) verifies sector rules, representative slack calculations, bounds and negative controls against [the expected values](../../../checks/tracking.json). The enclosed standing harmonic, instantaneous response, signed spectra and completeness of the scans are inputs or reported results outside that public replay.
