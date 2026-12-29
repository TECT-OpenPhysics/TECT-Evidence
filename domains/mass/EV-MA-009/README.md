# EV-MA-009 | The reduced cubic rate is removable

29 December 2026 · Conditional E1 · [Full phase obstruction](../EV-MA-008/README.md) · [Linear form](../EV-MA-007/README.md) · [Map](../../RESEARCH-MAP.md)

**After removing the overall phase and axial translation, the same quadratic shape control admits a cubic correction.** For the specified finite EXCH standing sheet this gives a small-deformation estimate over times proportional to the inverse squared initial size. The public derivation assumes the finite spectral separation below. The public check independently counts the offset and symmetry tests and checks synthetic algebra.

## Reduced target

Keep the side-16 torus, rectangular radii 15 and 30, charge $11008/27$, mean index momenta $(0,43/432,43/432)$, original coefficients and canonical time. Use the phase frame of EV-MA-007. Let $w$ be the displacement from the reference after choosing phase and axial position by the two equations $r(w)=Y^T(-J)w=0$ with the notation of that record. The angle derivative is invertible since $r(JF)=Y^TF>0$. The exact level imposes

$$
 F^Tw=-(\bar Q(w),p_x(w))^T,\qquad
 \sum q\|w_{b,n}\|^2=0,\qquad q=(n_y-b,n_z-b).
$$

Here $b=1,2$ are the charge weights. The first two conditions are solved by an axial correction of order two without changing the transverse balances or the slice. Indeed $F^TF>0$ and $r(F)=0$ by parity. The angle velocities in this frame are quadratic because $r(JLw)$ is linear in $F^Tw$. Hence $\dot w=JLw+O(\|w\|^2)$. Only the two symmetry directions have been removed. A finite stabilizer can be handled by averaging the correction over its elements.

Define $\alpha(q)=(q_1+q_2)/100$ for $0<|q|^2<16$ and zero elsewhere. Write $B=\sum\alpha(q)\|w_{b,n}\|^2$. On this slice the unhalved EV-MA-007 form is

$$
 P_2=\langle w,Lw\rangle+(p^Tw)^2-B,\qquad p=\nabla p_x .
$$

Its positive quadratic bound follows from EV-MA-007. The $p$ square is fourth order on the exact level.

## The division test

Let $E=\bar H-\mu\bar Q$ and $E_3$ be its cubic Taylor term. Adding $2E_3$ replaces the bare Hessian contribution by twice the conserved energy difference through degree three. The remaining cubic rate is $DE_3[J\nabla B]$. The generator of $B$ multiplies each oriented pair $(w_q,\overline{w_{-q}})$ by $-2\mathrm i\alpha(q)$.

Transverse translations require the three offsets to sum to zero. For a monomial $m$ in $E_3$ let $\delta\alpha$ be the sum of their weights. A zero offset makes $\delta\alpha=0$. This accounts for the disappearance of the EV-MA-008 witness. Reflection requires an even number of sine factors. The compensated half shift requires an odd sum of order parities, with the opposite parity used for the reservoir within each sector.

Use signed frequencies of $D_qH_q$ from EV-MA-007 with linear evolution $\exp(-\mathrm i\omega t)$. For nonzero $\delta\alpha$ the finite input is

$$
 |\delta\omega|=|\omega_1+\omega_2+\omega_3|\ge 10^{-9}.
$$

The underlying computation uses interval matrix entries and integer residual bounds for trial bases. For each of the 90,352 sector tests it subtracts the three spectral enclosure radii from a minimum absolute sum of centers. This lower bound is in inverse model time. It only applies when the numerator is nonzero. Neither the stationary solver nor the numerical frequency enclosures are reproduced here.

Add $-2(\delta\alpha/\delta\omega)m$ for each monomial with nonzero numerator, including its coefficient. Its derivative cancels $-2\mathrm i\delta\alpha\,m$. Add nothing for zero numerator. The conjugate ratios agree. The resulting real control $V$ is comparable to $\|w\|^2$ and $|\dot V|\le C\|w\|^4$. Integrating $|\dot V|\le C' V^2$ up to first exit gives $\|w(t)\|\le C_1\epsilon$ for $|t|\le c_1\epsilon^{-2}$ and sufficiently small $\epsilon=\|w(0)\|>0$. The constants are existential. No angle bound, all-time stability, cutoff limit or physical observation follows.

## Public checks

Run `python -I -B checks/shape.py` and `python -B checks/verify.py`. The [script](../../../checks/shape.py) starts from physical Fourier boxes. Expect [4,192 signed offsets, 78,800 triples with nonzero weight sum and 5,647 distinct triple classes](../../../checks/shape.json). Each class has 16 sector tests. The synthetic correction is $1/50$. Exact and touching zeros must both fail separation. These controls cannot replace the spectral input.
