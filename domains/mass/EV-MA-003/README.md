# EV-MA-003 | The first new odd harmonic in the order field

22 December 2026 · E1 · Finite nonlinear EXCH · [Earlier comparison](../EV-MA-002/README.md) · [Evidence map](../../RESEARCH-MAP.md)

**The sign persists, but the step size grows.** At fixed conventions, the change in the constrained energy curvature from cutoff 4 to 5 is more than a million times the preceding change. Its size is about 0.219 percent of the magnitude at cutoff 4. These statements are conditional on the three response intervals below. The earlier small step alone was a poor guide to this one.

## Quantities and assumptions

Use a periodic box of side 16, total charge $11008/27$, both transverse total index momenta equal to this charge, and the original coefficients and canonical time. The two rectangular Fourier masks have radii $K$ and $2K$. Write $\kappa=\pi/8$ and $V=16^3$. On the local branch let $p$ be mean axial index momentum and $\nu$ its angular speed multiplier. Length displacement has total momentum $P=V\kappa p$. If the branch minimizes the energy locally at fixed momenta and charge with $d\bar H=\nu\,dp$, then the curvature of total energy is

$$
 C_K=\frac{1}{V\kappa^2\sigma_K},\qquad
 \sigma_K=\left.\frac{dp}{d\nu}\right|_0.
$$

| $K$ | Reported interval for $\sigma_K$ |
|---|---|
| 3 | [−6.13149825073068, −6.13149825073067] |
| 4 | [−6.13149826262583, −6.13149826262582] |
| 5 | [−6.144935066211741, −6.144935066211740] |

The first two inputs are from [EV-MA-002](../../../checks/cutoffs.json). The third is the reported response of the reconstructed EV-MA-003 sheet. Each interval is an input to this excerpt. With $d_K=C_K-C_{K-1}$, rational bounds yield $C_5<0$, $d_5\in[5.645889082975,5.645889082981]\,10^{-7}$ and $d_5/d_4\in[1127132.549,1127134.445]$. Interval widths include rounding of the input slopes.

## Why the position test changes

Write $F=A\cos x+B\cos 3x+C\cos 5x$ with real vector coefficients and $x=\kappa X$. After removing the common transverse phase the weighted texture on a standing sheet is $\kappa^2\|F\wedge F'\|^2$. Put $u=A\wedge B$, $w=A\wedge C$, $t=B\wedge C$. Its second complex Fourier coefficient is

$$
 D_2=\kappa^2(\|u\|^2+4u\cdot w+2u\cdot t+7w\cdot t+3\|w\|^2).
$$

The check derives each coefficient by multiplying signed Fourier terms. For the planar controls $A=e_1$, $B=e_2$, and $C$ equal to $0,e_1/2,e_1+e_2$, the three values of $D_2/\kappa^2$ are $1,0,-1$. These are algebraic examples. In particular, the old two-term expression can miss a zero. When the reference is nonzero, its phase relative to the reference reads displacement modulo 8. The reconstructed profile has a reported positive value near $5.654\,10^{-10}$. The profile itself is outside this check.

## Reproduction and limits

From the root run `python -I -B checks/fifth.py` and `python -B checks/verify.py`. Compare [the script](../../../checks/fifth.py) with [the expected output](../../../checks/fifth.json). Expect 26508 real coordinates, 1184 paired blocks, controls 1, 0, −1 and the positive step ratio above. Unequal comparison units, an omitted coordinate, an incorrect response interval or a failed stability or detector test would require revisiting the inference.

The count does not test a Hessian. This excerpt omits the field equations, stationary solve, normal stability certificate and numerical profile evaluation. The three finite values and symbolic detector identity give no convergence test, mass calibration or independent observation.
