# EV-MA-008 | An exact cubic resonance in the full linear control

29 December 2026 · Conditional E1 · [Linear form](../EV-MA-007/README.md) · [Evidence map](../../RESEARCH-MAP.md)

**No autonomous cubic correction cancels the rate of the full EV-MA-007 form on all exact-level curves.** The obstruction uses the neutral phase coordinate and an oscillator with its opposite frequency. It survives at exactly fixed charge and all three momenta. It does not establish a change of shape, nonlinear instability or secular growth for arbitrarily long times.

## Target and level

Keep the [same standing sheet](../EV-MA-006/README.md) at radii 15 and 30, side 16, charge $11008/27$, mean index momenta $(0,43/432,43/432)$ and original time. Use the weighted phase frame of EV-MA-007. Write $u$ for the displacement, $E=\bar H-\mu\bar Q$, $L=E''$, $T=E'''$ at the sheet, $A=JL$, $J=-\mathrm i$. Let $W$ multiply the two fields by 1 and 2. The target is the unhalved sum of the transverse and axial forms in EV-MA-007, including the squared neutral coordinates.

Let $f$ be the charge gradient, $n_0=Jf$ and $y$ the first column of $Y$ from EV-MA-007. In the real cosine sector $Ly=f$ and $M=f^Ty>0$. For the phase coordinate $r=y^T(-J)u$, exact charge gives $f^Tu=-\bar Q(u)$, so

$$
 \dot r=\tfrac12(T[y,u,u]-\langle u,Wu\rangle)+O(\|u\|^3).
$$

The second term inside the parentheses is essential. The first-order constraint alone would miss it.

## A periodic first variation

Take the two offsets $\pm(20,-20)$ after removing the transverse carrier. Both reservoir rows survive and the order rows are absent. Let $G$ be the real stripped reservoir profile and choose a real unit axial eigenfunction $\phi$ of multiplication by $G^2$ compressed to the 61 Fourier coordinates through 30. Write $\lambda$ for its eigenvalue. The pure reservoir energy in the frame, up to terms at most linear in that field, is the mean of $c|\chi|^2/2+|\chi|^4/4$ with $c=1-2\mu$. Its two Hessian entries on this wave are $A_\lambda=c+3\lambda$ and $B_\lambda=c+\lambda$. Set $R=A_\lambda/B_\lambda$, $\omega=\sqrt{A_\lambda B_\lambda}$.

In stripped coordinates the wave $h$ is zero in the order field and has reservoir component

$$
 \sqrt2\cos(20\theta_2-20\theta_3)\,\phi(\theta_1)
 (\cos\omega t-\mathrm i\sqrt R\sin\omega t).
$$

Then $v=a n_0+h$ is an exact periodic linear solution. At each point it is the derivative of an admissible curve. Restore the carrier, add $\epsilon h$ to the sheet scaled by $\sqrt{1-\epsilon^2\bar Q(h)/\bar Q_*}$, and apply the weighted phase $\exp(\epsilon a JW)$. Opposite offsets and real axial profiles balance all momenta.

## Why a cubic correction fails

On this witness the small-offset shift and axial momentum terms give zero at order three. The bare Hessian term gives a total derivative $-\partial_t T[v,v,v]/3$. For the remaining phase square use $r(v)=aM$. Pure phase terms cancel by twice differentiating stationarity along the phase orbit. Mixed terms with just one wave vanish by transverse averaging. Put $g=\langle G y_\chi\phi^2\rangle$, where $y_\chi$ is the stripped reservoir response. The quartic term contributes $2g(3\cos^2\omega t+R\sin^2\omega t)$ to $T[y,h,h]$. The resulting period mean of the cubic rate is

$$
 a\Gamma_\phi=aM[(3+R)g-(1+R)].
$$

A cubic jet adds the derivative of a periodic function along $v$, with zero mean. This proves the obstruction as soon as $\Gamma_\phi$ is nonzero. The exact frequency sum is $0+\omega-\omega$. No numerical frequency matching is needed. For the nonlinear solution starting on the stated curve, smooth dependence gives a one-period change $\epsilon^3(2\pi/\omega)a\Gamma_\phi+O(\epsilon^4)$ at fixed direction. The estimate does not justify iteration to unbounded times.

## Reproduce the public subset

The following outward bounds are inputs to this public calculation. They use the stationary solver and real cosine response solve, which are outside the public subset.

$$
 c>.386,\quad .693<M<.694,\quad \|G\|_\infty<.064,\quad
 \|G\|_\infty\|y_\chi\|_\infty<.047 .
$$

Thus $|g|<.047$ and $1\le R\le1+2(.064)^2/.386$. For $a=1$ every such real eigenfunction has $-1.54<\Gamma_\phi<-1.25$. Reversing $a$ reverses the sign. Setting $a=0$ gives zero in this test. Removing the phase coordinate changes the question.

Run `python -I -B checks/cubic.py` and `python -B checks/verify.py`. The [rational check](../../../checks/cubic.py) tests both masks, four-point averaging, eight input corners and null and reversed signs against [expected values](../../../checks/cubic.json). It does not independently reconstruct the input intervals.
