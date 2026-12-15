# EV-QC-003 · Do the same inputs and local statistics fix a joint law?

16 December 2026 · E1 · Preparation example

**No.** Keep the four fields, their two moments, the two locations and the reading rule fixed. Give positive mass to every field in both trials. At either location separately both laws give fair signs. The simultaneous raw product has opposite means.

## Common inputs and rule

Use the [opposite-center profiles](../EV-QC-002/README.md) on a periodic circle with normalized angular integration. For source signs $c,d$ in $\{-1,1\}$ take

$$
u(z)=e^{3iz}(1+e^{iz})^3,\qquad v(z)=u(\pi-z),
\qquad W_{cd}=(cu+dv)/\sqrt{20}.
$$

Use the same real center readings $X=W_{cd}(0)/M$, $Y=W_{cd}(\pi)/M$ with $M=8/\sqrt{20}$. Thus $(X,Y)=(c,d)$. The signs label the input before observation. No detector setting is randomized and no output is discarded.

The disjoint mode supports give mean square 2. The coefficients of $20|W_{cd}|^2$ are 40 at zero, 12 at each of $\pm2$, and $cd(-1,3,-3,1)$ at $6,8,10,12$ with their reflections. Squaring and summing the coefficients gives the same mean fourth power $1928/400=241/50$ for every field.

## The free weight

Assign the prior mass $(1+\rho cd)/4$ to input $(c,d)$, with $-1<\rho<1$. Summing over either source sign gives probability one half for the other. Each local mean is zero and each variance is one. Direct summation gives $\mathbb E[XY]=\rho$.

| Law | ++ | +- | -+ | -- | Raw product mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| First | 3/8 | 1/8 | 1/8 | 3/8 | 1/2 |
| Second | 1/8 | 3/8 | 3/8 | 1/8 | -1/2 |
| Independent | 1/4 | 1/4 | 1/4 | 1/4 | 0 |

Eight equally weighted draws with the corresponding multiplicities implement each row. The independent row requires a choice about sampling. The two moments and one-site frequencies cannot select it. A change in the allowed input law is enough to change the joint mean.

## Replay and scope

Run from the repository root with Python and its standard library.

    python -B checks/sampling.py
    python -B checks/verify.py

[Source](../../../checks/sampling.py) · [Expected output](../../../checks/sampling.json) · [Evidence map](../../RESEARCH-MAP.md) · [Citation guide](../../../CITATION.md)

Expect the moment pair 2 and 241/50 and the three raw means in the table. Reject this example if either marginal changes, a mass vanishes in the displayed laws, a moment differs or the fixed readings fail to give these raw products.

This excerpt tests four Fourier preparations. It does not derive a physical sampling law, verify an invariant measure for the nonlinear evolution, reconstruct an experiment or establish a nonclassical correlation. The modes are extended over the circle. Agreement of one reading per site is weaker than agreement of the full regional fields.
