# EV-QC-001 · What a common phase can explain

**Quantum correlations · E1 · 16 December 2026.** Two spatial records can determine one another without ruling out a classical explanation. A single classical phase can even produce a cosine in the Pearson correlation. This example shows why the range of the actual measurement matters in a Bell test.

## What is shared?

Take exact complex field data at one time on a periodic box, with finitely many Fourier modes. Inside either of two disjoint open regions choose a small coordinate box. In a direction with maximum frequency index $K$, take $2K+1$ distinct angular nodes. Multiplying each evaluation row by the phase of index $K$ converts the Fourier matrix to a Vandermonde matrix on distinct points of the unit circle. Its determinant is nonzero. Taking the product grid over all coordinates recovers every coefficient.

Thus each full regional record determines the other. If the allowed pair is $(u,T u)$, fixing $u$ leaves just one possible partner. Arbitrary pairs cannot be joined. This uses exact data. A few detector values need not determine the field, and recovery from a small region may be sensitive to noise.

The same graph nevertheless supports a classical probability law. For any positive law of $u$, draw it once and return $u$ and $Tu$. Conditional on that draw the records are deterministic, so the joint law is a mixture of products of point masses. Statistical dependence alone cannot certify entanglement.

## A bounded test on common samples

Assume the same preparation distribution for every pair of choices. Both sides keep all samples. Each output depends only on the shared data, its own setting and optional conditionally independent local randomness. The conditional means $a_0,a_1,b_0,b_1$ lie in $[-1,1]$. The Clauser, Horne, Shimony and Holt (CHSH) score uses **raw product means** $E_{ij}$. Conditional factorization gives

$$
|E_{00}+E_{01}+E_{10}-E_{11}|
\le \mathbb E\big[|b_0+b_1|+|b_0-b_1|\big]
=2\mathbb E \max(|b_0|,|b_1|)\le2 .
$$

A passive choice selects how to read the same record. A physical intervention that changes the remote response needs its own analysis.

## Eight identical trials across all choices

Take the uniform law on $\varphi=(2k+1)\pi/8$ for $k=0,\ldots,7$. At angle $\alpha$ read $\cos(\varphi-\alpha)$. Use $0,\pi/2$ on one side and $\pi/4,-\pi/4$ on the other. The first two circular moments vanish by the geometric sum. Every reading has mean zero and variance $1/2$. The product-to-sum identity gives a raw mean of $\cos(\alpha-\beta)/2$ for two angles. Binary signs have no ties.

| Statistic | Each of 00, 01, 10 | 11 | Four-term score |
|---|---:|---:|---:|
| Raw products | $\sqrt 2/4$ | $-\sqrt 2/4$ | $\sqrt 2$ |
| Sign products | $1/2$ | $-1/2$ | $2$ |
| Pearson coefficients | $\sqrt 2/2$ | $-\sqrt 2/2$ | $2\sqrt 2$ |

The signs differ twice in eight trials for each of the first three setting pairs and six times for the last pair. Standardization divides each reading by its standard deviation. The result can reach $\sqrt2\cos(\pi/8)>1$, so the last row does not use unit-bounded outcomes. Its value gives no Bell violation.

## Reproduce this excerpt

Use this page, the [calculation](../../../checks/phases.py), [output](../../../checks/phases.json) and [pinned dependencies](../../../requirements.txt) at the same commit. From the repository root run

    python -B checks/phases.py
    python -B checks/verify.py

Expect eight sign profiles, corner scores -2 and 2, and the three scores above. The calculation checks the exact moments and the loss of the unit bound.

The probability law is an example. This excerpt treats finite reconstruction and passive response functions. It does not derive a specific field preparation, independent interventions, quantum probabilities or an experimental result. See [Brunner et al., Bell nonlocality, v3](https://arxiv.org/abs/1303.2849) for the local-model assumptions and [Horodecki et al., Quantum entanglement, v2](https://arxiv.org/abs/quant-ph/0702225) for the separate question of quantum separability.
