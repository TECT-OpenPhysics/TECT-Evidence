# EV-ST-021 · A second calculation of the degree-84 response

**15 December 2026 · E1 · Algebraic excerpt.** We obtain the [EV-ST-020](../EV-ST-020/README.md) normalized response by transporting seven momentum components and evaluating a linear functional in descending degrees. This implementation knows the earlier claim and its comparison value. It imports no earlier calculation. Both methods share the same mathematical polynomial. This is an internal cross-check.

## Inputs and forcing

Use the two paths, sites, mode matrix, $A,B,K,D,V$ and fast projection $\Pi$ defined in [the polynomial specification](../EV-ST-020/README.md). For the thirteen dual slots solve the forced linear equations

$$
(\mathcal A + A_{ii}) w_i=-\partial_i V,\qquad W=\sum_i (Kx)_i w_i .
$$

A neutral coefficient is set to zero after testing that its forcing is zero. Differentiating the earlier scalar equation gives exactly this vector problem. The code obtains its forcing directly from products of Fourier waves. Use $u_c=x_j x_{\hat j}$ for each opposite pair, including the middle square. In logarithmic coordinates let $D_c=u_c\partial_{u_c}$ and set

$$
F=\Pi(W^2)/2,\quad v=-\Pi W,\quad
H_{ij}=\Pi[(\mathcal K u_i)(\mathcal K u_j)]/(u_i u_j),\quad
\omega_i=\mathcal B u_i/u_i .
$$

Here and below $i,j$ in paired quantities run over seven products. The quotients in $H$ encode Laurent shifts. They introduce no evaluation at a zero coordinate.

## Vector transport

The auxiliary Hamiltonian in logarithmic variables and their momenta $t$ is

$$
h=\omega\cdot t+\tfrac12 t^t H t+F .
$$

Solve for the invariant momenta $t=T(u)$ with no constant terms. Set $U=HT$. Each component is determined in increasing even layers by

$$
(\omega+U)\cdot D T_c=-D_c F-\tfrac12 T^t(D_c H)T .
$$

Only the matrix is differentiated on the right. The coefficient of $u^a$ is solved with divisor $\omega\cdot a$. These equations follow directly from the Hamilton equations. They also follow by logarithmic differentiation of the unmarked equation in EV-ST-020, so uniqueness identifies the two solutions. At each exponent the vector output must be parallel to that exponent. We test this after solving.

All nonconstant entries of $H$ are diagonal transfers $u_j/u_i$ in slot $ii$. This follows by pairing the two quadratic waves and is tested on the projected products. A transfer in a force has two factors divisible by $u_i$. A transfer in the transport velocity has one such factor and acts on a test monomial containing $u_i$. Each final exponent dominates both inputs separately, including at the middle square. The target box is therefore closed for this extraction.

## Descending moments

Let $m=(6,6,6,3,7,7,7)$. The layer is the total exponent in either block. Set $f_m=1$. For odd layers descending from 19 to 1 solve

$$
 f_a=-\frac{1}{\omega\cdot a}
 \sum_{b\ne0,\ a+b\le m} (a\cdot U_b) f_{a+b}.
$$

Then $f$ kills every derivative along the graph within the projected box. Applying it to $v$ gives the obstruction $\sum_a f_a v_a$ directly. In the earlier scalar construction a change of the primitive adds a derivative. The same functional kills this change and takes the target monomial to one, proving that the two normalizations agree.

## Reproduction

From the repository root with the pinned requirements installed run

    python -B checks/moments.py
    python -B checks/verify.py

The [program](../../../checks/moments.py) uses integer arithmetic. Compare with [moments.json](../../../checks/moments.json). The verifier prints `PASS: EV-ST-021 backward moments match moments.json`. The new field is selected in increasing prime order above 60000, with the least element of order 112. The comparison field uses the earlier root.

| Prime | Root | Result |
|---:|---:|---:|
| 60257 | 50 | 6312 |
| 50513 | 13547 | 21159 |

The 12 paired quartets among 588 are checked before division. Every proper paired weight is invertible. Prime 50177 with root 128 is deliberately rejected for an improper zero. Over the field of 112th roots the coefficients have only unit denominators under each accepted specialization. Either nonzero reduction rules out exact zero. For each field the output gives the source counts, forward layer sizes and sums, backward counts and sums, and twelve contributions in lexicographic order. Each grouped integer sum fits in signed 64 bits by the program's bound.

The original stationary curve, constrained action, orbit and transfer to the original parameter are outside this excerpt. The residues have no experimental units. The calculation supplies neither a physical speed nor independent validation of an observation.
