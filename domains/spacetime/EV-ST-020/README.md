# EV-ST-020 · An exact nonzero coefficient at degree 84

**15 December 2026 · E1 · Algebraic excerpt.** This is the paired polynomial calculation motivated by the [shifted trace question](../EV-ST-019/README.md). Its linear response at a particular monomial is nonzero. The calculation includes a nonlinear correction to the observable.

The theorem here concerns a normalized equation. Connecting it to the original dynamics additionally requires a stationary branch, control of the eliminated modes, a reconstruction of the position rate and a proof of specialization to the original parameter. This excerpt does not contain those steps. The two integer residues cannot be used as velocities, experimental observations or estimates of a time scale.

## Definition

Use two paths with lengths $n=7,6$, signs $+1,-1$ and sites $k=1,\ldots,n$ carrying indices $2k-n-1$. Let $U$ be block diagonal with entries $\sqrt{2/(n+1)}\sin(kj\pi/(n+1))$ on each path. Put $\theta_j=j\pi/(n+1)$. Use the diagonal weights $A,B$ given by the block sign times

$$
2\cos\theta_j,\qquad \frac{2(1+n\cos(2\theta_j))}{n+1}
$$

respectively. Let $K=U^T\operatorname{diag}(\text{signed site indices})U$. For any such matrix $D$ write $\mathcal D=(Dx)\cdot\nabla_x$. Use $\mathcal A,\mathcal B,\mathcal K$ for the three derivatives.

For thirteen commuting variables $x$, form a Laurent polynomial $D(z)$ by multiplying the first block of $Ux$ as a Laurent series by the second block with powers reversed. Explicitly each first-block entry at index $k$ and second-block entry at $l$ contribute their product to $D_{k-l}$. Define

$$
V=\sum_j (1-4\mathbf 1_{|j|\le6})D_jD_{-j},
\qquad \mathcal A S=-V,\qquad W=\mathcal K S.
$$

Use only terms with two variables in each block to solve for $S$. The zero-weight coefficients of $S$ are set to zero. To see why this works, pair $j$ with $\hat j=n+1-j$ within each path. Let $\Pi$ retain terms with precisely equal counts of each distinct opposite pair. The middle slot of the first path is fixed by pairing. The only zero sums for the quartic are the twelve paired quartets, as also certified below. Under site reversal path mode $j$ has sign $(-1)^{j+1}$. A first-path pair is even and a second-path pair odd. Thus a paired quartic is odd while $V$ is even.

## The response equation

Use the seven products $X_{[j]}=x_jx_{\hat j}$, including the middle square. List the first four products in increasing $j$ on the first path, then the first three on the second. A layer $k$ uses $k$ products in each block. Let $\xi^2=0$ and start with zero constant term. At each proper layer solve

$$
\mathcal B T+\frac{1}{2}\Pi\big((\mathcal K T)^2\big)
+\frac{1}{2}\Pi(W^2)-\xi\Pi W=0.
$$

Use the coefficient box bounded by $m=(6,6,6,3,7,7,7)$. At layer 21 the $\mathcal B$ weight of $X^m$ vanishes since the signed diagonal sums are zero on each path. Retain the coefficient of $\xi X^m$ in the left side before division. Its ordinary degree in $x$ is 84.

**Claim.** This residual is nonzero in characteristic zero.

For the recursion, layers 1 and 2 receive the two explicit sources. Add the ordered products from all lower layers with indices summing to $k$. Odd layers carry the marker, so omit products of two odd layers. A monomial with exponent $a$ contributes to its derivative under $\mathcal K$ by the factors

$$
K_{ij}(1+\mathbf 1_{i=\hat i})a_{[i]}x_j/x_i .
$$

Upon pairing two such factors the output is the sum of input exponents, possibly with one product transferred to a second product. In the latter case both inputs had to contain the product being reduced. The output therefore dominates both inputs componentwise. Nothing dropped outside the box can return. Divide the negative of the accumulated coefficient by its $\mathcal B$ weight below the last layer.

## Exact checks

All constants lie in the cyclotomic field of order 112. The two normalization factors are $1/2$ and $\sqrt{2/7}$. The field contains the latter via $\sqrt2$ and the quadratic Gauss sum at 7. A sign change of an entire block cancels. The [program](../../../checks/paired.py) evaluates the recurrence using the following maps on a primitive root of order 112.

| Prime | Root image | Summation | Residual |
|---:|---:|---|---:|
| 50513 | 13547 | Unordered with multiplicities | 21159 |
| 50849 | 48537 | Ordered in reverse | 11921 |

The program checks primality, root order, both path bases, the 588 possible quartets including zero numerators, and the denominators of every proper paired layer. There are 12 zero quartic weights with the indicated pairs, and no other zero weights among the quartets. The projection uses integer counts throughout. Neither specialization divides by the top zero. All denominators used in the computation are units under the respective maps, so either nonzero image establishes the claim. Grouped integer sums are bounded by $17(142)^2p^2<2^{63}$ at both primes. The code also checks a second quadratic contraction and explicit low layers. The two evaluations share code and do not count as independent replication.

Use the pinned dependencies from the repository root and run

    python -B checks/paired.py
    python -B checks/verify.py

Compare with [paired.json](../../../checks/paired.json). Each stage lists layer, box count, nonzero count and modular sum before division. The verifier prints `PASS: EV-ST-020 paired recurrence matches paired.json`. The [research map](../../RESEARCH-MAP.md) and [citation guide](../../../CITATION.md) identify the edition and reproduction scope.
