# EV-MA-001 · Signed translation and the initial velocity of a sheet

20 December 2026 · E1 · Conditional calculation, mixed outcome

A velocity measured from a spatial pattern can initially vanish despite nonzero momentum. It can also have opposite signs at identical conserved quantities. This excerpt tests the distinction between that rate and a leading finite-window mean. It uses the [standing sheet convention](../../spacetime/EV-ST-015/README.md) in the same checkout.

## Assumptions for the calculation

Use canonical time, volume $V=16^3$, axial angle $x=\kappa X$ with $\kappa=\pi/8$, and order and reservoir masks 3 and 6. Suppress transverse carrier factors of frequencies $(1,1)$ and $(2,2)$ respectively. Use real stripped profiles

$F=A\cos x+B\cos3x,\qquad G=g_0+\sum_{j=2,4,6}g_j\cos jx,$

with independent real vectors $A,B$ and $g_6>0$. Brackets denote spatial means. Choose $h=\sum h_j\sin jx$ at the same three even frequencies. Put $q=\langle |F|^2/2+G^2\rangle$ and $r^2=1-\tau^2\langle h^2\rangle/q$ with $r>0$. Prepare $(rF,rG+i\tau h)$. Charge is unchanged. For the mean index momentum with weight $n/2$ per squared Fourier coefficient of either field,

$p=r\tau(g_2 h_2+2g_4 h_4+3g_6 h_6).$

Changing the sign of the kick preserves energy when the reservoir enters only through its magnitude and the real part of the exchange pairing with the squared order field. It also preserves the initial order pattern.

## What moves at the initial instant?

Measure $W=\sum_j\|\Psi\wedge\partial_j\Psi\|^2$ in length units. Lift $-\arg\langle W e^{-2ix}\rangle/(2\kappa)$ continuously to measure position. A shift by one length unit increases this reading by one. For the reference, removing the positive factor $\kappa^2\|A\wedge B\|^2$ leaves $N^2$ with $N=-2\sin2x-\sin4x$. Its second Fourier coefficient is one.

An order variation $A(a\sin x+b\sin3x)+B(c\sin x+d\sin3x)$ changes the angle by $a+3b-c$ to first order. Assume the initial real order velocity divided by $r$ is $-2\epsilon\tau\Pi_3(Fh)$ with $\epsilon=1/16$ and the order mask $\Pi_3$. Imaginary variations drop out at the real profile. The common factor $r^4$ cancels in the angle. Then

$\kappa\dot X(0)=-\epsilon\tau(5h_2+2h_4).$

- A pure sixth sine gives $p=3r\tau g_6$ and zero initial velocity.
- Taking $h=3g_6\sin2x-g_2\sin6x$ gives zero momentum. The two signs yield opposite angular rates of magnitude $15\epsilon g_6|\tau|$.

## What requires additional input?

Suppose the mean constrained energy has expansion $e(p)=e(0)+p^2/(2\sigma)+O(p^4)$, with fixed charge and transverse momenta and $\sigma<0$. The total length momentum is $P=V\kappa p$. Thus total curvature is $1/(V\kappa^2\sigma)$. If an auxiliary translation angle obeys $\dot\alpha=p/\sigma+O(d^2)$ uniformly and the detector differs from $\alpha/\kappa$ by $O(d)$ for perturbation size $d$, the mean length speed over duration $T$ is

$P/(V\kappa^2\sigma)+O(d^2+d/T).$

For the sixth kick with $d=O(|\tau|)$ this gives leading speed $3g_6\tau/(\kappa\sigma)$ on inverse-amplitude windows. The endpoint error cannot be differentiated into an instantaneous law.

## Reproduction and limits

Run the commands below with Python 3.12 and SymPy 1.14 in the repository root. In the output, t denotes kick amplitude. Compare the [script](../../../checks/harmonic.py) with the [expected values](../../../checks/harmonic.json). The projection control checks that dropping the order mask changes the general polynomial.

    python -I -B checks/harmonic.py
    python -B checks/verify.py

Expect a zero sixth-kick rate, a matched angular rate of $-15\epsilon g_6\tau$ and the stated curvature conversion. Reopen if the harmonic, projection or translation sign fails. This checks algebra under the listed assumptions. It does not verify the equilibrium, its stability, the full dynamics, the numerical curvature or persistence under changes of cutoff. No particle mass, gravitational response or independent physical observation follows.
