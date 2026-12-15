# EV-ST-025 · A smaller overlap can give a larger point response

**Finite Fourier calculation · E1 · 15 December 2026.** Two wave packets each vanish at the center of the other. As their spacing increases, their integrated overlap decreases. The value of a projected cubic product at the first center increases over the same three spacings. This example isolates one reason to check how a local signal is computed before inferring its isolation.

## Inputs and measurements

On a circle of length $2\pi$ use the mean integral and let $P_c$ retain Fourier indices of absolute value at most $c$. Define

$$
U(z)=\frac13\sum_{k=-4}^{4}e^{ikz},\qquad V(z)=U(z-D),
\qquad D=\frac{2\pi j}{9},\quad j=2,3,4 .
$$

These packets are real and have unit mean square. The geometric sum gives $U(0)=V(D)=3$ and $V(0)=U(D)=0$. Compare the overlap $O=\langle U^2 V^2\rangle$ with $X_c=P_c(U V^2)(0)/3$.

| Separation in grid steps | Overlap | Point response at cutoff 6 | Full product |
|---|---:|---:|---:|
| 2 | 0.268919 | 0.012396 | 0 |
| 3 | 0.148148 | 0.024691 | 0 |
| 4 | 0.114565 | 0.077961 | 0 |

Nonzero entries are rounded down with error below one millionth.

## Derivation

For $|m|\le 8$ the coefficient of $U^2$ is $p_m=1-|m|/9$. The shift multiplies it by $e^{-imD}$. For $c\ge4$ let $b_m$ be the number of integers $k$ from $-4$ to $4$ with $|k+m|\le c$, divided by nine. Multiplication, projection and evaluation at zero give

$$
X_c=1+2\sum_{m=1}^{8}p_m b_m\cos(mD).
$$

At cutoff four $b_m=p_m$, so Parseval gives $X_4=O$. In fact $O=1/(9\sin^2(D/2))$. To see this, multiply the Fourier sum for $O$ by $2-2\cos D$. Extend $p_m$ by zero. The coefficient $2p_m^2-p_{m-1}^2-p_{m+1}^2$ is $4/9-2/81$ at zero, $-2/81$ for $1\le |m|\le8$ and $-1/81$ for $|m|=9$. Summing at a nontrivial ninth root gives $4/9$. At cutoff twelve every product mode survives and $X_{12}=U(0)V(0)^2/3=0$. At cutoff six the shifted indices receive different weights. The three values above disprove a common monotone decrease.

## Reproduction and limits

Use this page, the [rational calculation](../../../checks/packets.py) and [stored intervals](../../../checks/packets.json) at the same commit. The program needs only Python's standard library. The combined verifier uses the [pinned environment](../../../requirements.txt).

    python -B checks/packets.py
    python -B checks/verify.py

The integer interval endpoints use scale one million. For example, the far point response is between 77961 and 77962 in those units. For the two irrational cosines the program bisects the isolated roots of $8x^3-6x+1$ in $(0,1/2)$ and $(-1,-1/2)$. The middle cosine is $-1/2$. The evaluation error uses $|T_m'(x)|\le m^2$ for the Chebyshev polynomial, from $|\sin(mD)|\le m|\sin D|$ and continuity. The combined check compares all three rows to the stored result.

This is a direct cubic term with coefficient one. The calculation contains no evolving background, charge adjustment, energy localization proof or clock rate. It gives no propagation speed or observational test. The [previous example](../EV-ST-024/README.md) treats timing under a specified frequency law.
