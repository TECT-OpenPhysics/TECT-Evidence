# EV-QC-004 · A trial-selection check for CHSH

16 December 2026 · E1 · Exact initial-state example

**A score of four can appear after deleting zero outcomes from a local table.** Constant single-site and coincidence rates do not suffice to restore a common sample. This is a test of the hypotheses of an inequality.

## The bound being tested

For one common source distribution and conditional response laws that factor into a function of the local setting and source at each site, the CHSH combination is bounded in absolute value by two for outputs in $[-1,1]$. Indeed, for conditional means $a_0,a_1,b_0,b_1$ in that interval,

$$
|a_0(b_0+b_1)+a_1(b_0-b_1)|\le |b_0+b_1|+|b_0-b_1|\le2.
$$

Integrate over the same source law for all four terms. See [Brunner et al., Bell nonlocality, equations 2–4 and section VII.B](https://arxiv.org/abs/1303.2849v3) for the framework and experimental qualifications.

## Eight inputs

Use the [two Fourier profiles](../EV-QC-002/README.md), with exactly the same [two input moments](../EV-QC-003/README.md). Let the source labels be bits $m,n$ and a sign $s$. For the imaginary unit $\mathrm i$ take

$$
c=s(-\mathrm i)^m,\qquad d=s(-1)^{mn}(-\mathrm i)^n.
$$

These unit phases preserve both moments. For setting bits $x,y$ read the real parts of $\mathrm i^x c$ and $\mathrm i^y d$ at the respective centers. At preparation the resulting local outputs are

$$
A_x=s\,\mathbf 1_{x=m}, \qquad B_y=s(-1)^{mn}\,\mathbf 1_{y=n}.
$$

Zero is an ordinary bounded output in the complete table. Use the four signs $+,+,+,-$ in the column order below.

| Protocol | 00 | 01 | 10 | 11 | CHSH |
| --- | ---: | ---: | ---: | ---: | ---: |
| Same uniform source, all trials | 1/4 | 1/4 | 1/4 | -1/4 | 1 |
| Same source, coincident nonzeros only | 1 | 1 | 1 | -1 | 4 |
| Half uniform, half targeted, all trials | 5/8 | 5/8 | 5/8 | -5/8 | 5/2 |

**Coincidence filter.** Each site accepts half of the inputs. Both accept a quarter, independently of the setting pair. Each retained sign is fair. But the accepted labels have $m=x,n=y$, a different subpopulation for every pair. This invalidates the common-law argument after conditioning.

**Targeted source.** In half the trials select $m=x,n=y$ in advance and randomize the sign. In the other half use all eight inputs uniformly. Every source label has positive probability for every pair. Here the dependence enters before measurement. This also invalidates the common-law argument.

## Replay and limits

    python -B checks/trials.py
    python -B checks/verify.py

[Source](../../../checks/trials.py) · [Expected output](../../../checks/trials.json) · [Evidence map](../../RESEARCH-MAP.md) · [Citation guide](../../../CITATION.md)

The standard-library calculation checks all four pairs, the two efficiencies, fair retained signs, full support for the biased source and the three scores. A different rate or product under these exact protocols refutes this table. Only the first row has both a common source law and complete trials. The other two rows are deliberately invalid comparisons. This excerpt establishes no physical setting mechanism, later-time response, spacelike separation, Bell violation or experiment.
