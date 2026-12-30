# EV-MA-020 | A direct fit half a corrected period apart

30 December 2026 · Conditional E1 · [Preparation](../EV-MA-016/README.md) · [Phase](../EV-MA-017/README.md) · [Full density](../EV-MA-019/README.md) · [Map](../../RESEARCH-MAP.md)

## Two actual profiles

Use side 16, cutoffs 15 and 30, charge $11008/27$, normalized momenta $(0,43/432,43/432)$, the exact previous initial family and original nonlinear EXCH time. Let $u=\kappa X_1$, $\kappa=\pi/8$, $\sigma=|s|$, $K_C=10^{120}\exp(10^{27}C)$ and $R_C=10^{-40}K_C^2$ for fixed $C>0$. With the exact coefficients of EV-MA-017 set

$$
\omega_s=\Omega+s^2\Delta,\qquad h=\pi/\omega_s,\qquad c=\cos(\omega_s t).
$$

Use $0<\sigma\le(10K_C)^{-1}$ and only pairs with both $t,t+h$ in $[-C/\sigma^2,C/\sigma^2]$. The lag is a half period of the corrected leading cosine. Periodicity of the entire solution is not assumed.

Let $W_0,W_1$ be the earlier and later structural densities. Fit $S_gW_0(u)=W_0(u-g)$ to $W_1$ by minimizing the volume mean square. Write $g$ for the minimum location lifted near zero and $E=W_1-S_gW_0$ for the resulting error. The axial optimum is unique modulo $\pi$, corresponding to eight model length units. No transverse position can be read.

## Relative shift and residual

Use the previous odd response $B$, tangent $p=-W_*'$ and projection $B=\beta p+B_\perp$. Put $r=R_C\sigma^4$. Uniformly,

$$
|g+2\beta s^2 c|\le 3\cdot10^9 r,\qquad
\|E+2s^2 c B_\perp\|_2\le3r .
$$

The magnitude coefficient $2\beta$ lies in $(0.0816431624,0.0816431626)$ and $2\|B_\perp\|_2$ in $(3.89955236,3.89955238)\cdot10^{-10}$. At a positive crest the shift is negative. The minimum mean square differs from $4s^4 c^2\|B_\perp\|_2^2$ by at most $3r(4s^2|c|\|B_\perp\|_2+3r)$. When $|c|\ge10^{-20}$ the fraction of the actual squared difference removed by fitting is between 0.650642027 and 0.650642030.

## Why the moving reference matters

The common even static response cancels in $W_1-W_0$ at second order. The earlier density is itself deformed. Both profiles have degree at most 60 and are within $10^{-6}s^2$ of the same reference in mean norm. Their second harmonic localizes every optimum. The curvature of half the loss is the correlation of the two spatial derivatives, with the earlier derivative shifted. On the enclosing interval its relative difference from $\|p\|_2^2$ is at most $10^6s^2$. Integration to the stationary point gives the estimates. Subtracting the two separate fits to the standing profile agrees with the direct angle within $9\cdot10^9\sigma^4$. Generic exact equality fails in the two-wave control.

At $c=0$ the minimum squared error is at most $4r^2$. For the pair $(-h/2,h/2)$ it is exactly zero whenever admissible. Complex conjugation combined with reflection of both transverse coordinates reverses time and fixes the prepared state. The original Hamiltonian and truncation are invariant, including the current quadratic forms since the second Pauli component changes sign in both factors. The density is transverse independent and unchanged by this reversal. Thus $W(-t)=W(t)$, and the fitted fraction is undefined for the identical pair. No strict lower bound for every pair follows.

## Reproduction and scope

Run `python -I -B checks/pair20.py`, compare [expected output](../../../checks/pair20.json) and run `python -B checks/verify.py`. The test checks rational error bounds and exact two-wave controls, including a positive derivative at the difference of two separate best fits. For that control take orthonormal cosine coefficients $(1,1)$ at waves 2 and 4. Change the first cosine amplitude to $r_0=1+10^{-6}$ and give the snapshots opposite first sine amplitudes $\pm(r_0+4\cos x)\tan x$ with $\tan(x/2)=10^{-7}$. Separate fits give angles $\pm x/2$. The derivative at their difference is nonzero.

The moment intervals and prior uniform estimates are supplied inputs. The checks do not reproduce the full spectral calculation or independently verify reversibility. Reopen on a changed lag, lost symmetry, failed curvature or invalid density estimate. The sufficient amplitudes are extremely small. No claim of rigid motion, permanent drift or experimental validation.
