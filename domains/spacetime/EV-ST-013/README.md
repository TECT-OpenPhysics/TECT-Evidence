# EV-ST-013 · Does the timing difference accumulate?

**14 December 2026 · E1 · Conditional proof and reproducible arithmetic**

[Two synchronized clocks](../EV-ST-012/README.md) can separate during the first cycle. Repeating that first delay would predict a steadily growing difference. For the spectrum specified below, even the second cumulative delay has the opposite sign. At first order the clocks keep exchanging the lead.

## What is compared

Count the same upward events at A and B from the common tick at zero. Let $T_{i,n}$ be the arrival time and $P_{i,n}=T_{i,n}-T_{i,n-1}$ the length of the preceding interval. The signed cumulative delay in model time is

$$
\Delta_n=T_{A,n}-T_{B,n}=\sum_{j=1}^n(P_{A,j}-P_{B,j}).
$$

Positive means B arrived first. The system evolves continuously. No preparation is repeated. Summing the delays themselves would count a single slow interval more than once. This statistic does not integrate a rate assigned away from the reference orbit.

## Assumptions of the public calculation

Take an analytic matched pair of preparations with signed amplitude $d$. Reversing the sign exchanges sites. Suppose the reference ticks are transverse and, for each fixed index, the derivative of the arrival difference is

$$
a_n=\partial_d\Delta_n(0)=\operatorname{Re}\sum_{j=1}^8 b_j\lambda_j^n,\qquad
\lambda_j=\exp(2\pi i t_j).
$$

For instance, for a periodic first variation with return matrix $U$, initial tangent $x$, linear event row $\ell$ and simple spectral projectors $\Pi_j$, take $b_j=\ell\Pi_j x$. This is the spectral expansion of $\operatorname{Re}(\ell U^n x)$. The event row must include the negative reciprocal of the reference crossing speed. Symmetry gives $\Delta_n=d a_n+O_n(|d|^3)$ at fixed $n$.

The [interval inputs](../../../checks/turns.json) are supplied results of a model calculation. Treat them here as hypotheses. Group 1 lists eight turns in cycles per return, the corresponding complex units and the weights in model time per unit amplitude. Divide turns and unit components by $10^{17}$ and weight components by $10^{12}$. Each component is within one last grid unit of its center. Assume exact unit moduli and consistency of each turn with its unit. The other groups are additional angle inputs for the finite resonance test. A repeated group of four equal rotations uses only one angle.

## Signed delays and a uniform bound

| Tick $n$ | Enclosure for $a_n$ |
|---|---:|
| 1 | [233.00109325, 233.00109326] |
| 2 | [−67.58097418, −67.58097417] |
| 3 | [137.89225887, 137.89225888] |
| 4 | [−142.07312029, −142.07312028] |
| 8 | [−20.86769207, −20.86769206] |
| 115 | [−7.72766004, −7.72766003] |

Use integer complex powers of the centers and add the error in each weight times the true unit power. For $q=10^{17}$ the power error of a rounded unit is bounded by $(1+2/q)^n-1\le 4n/q$ when $4n<q$. Signs alternate through tick 114. Ticks 114, 115 and 116 all have negative first derivatives. There is no strict alternating rule for all ticks.

Write $w_j=|b_j|$ and $D(t)=4\,\mathrm{dist}(t,\mathbb Z)\le |1-e^{2\pi i t}|$. For any consecutive block $I$ of length $N$, the triangle inequality and the geometric sum give

$$
|a_n|\le\sum_j w_j<268,\qquad
\left|\sum_{n\in I}a_n\right|\le\sum_j 2w_j/D(t_j)<7120.
$$

For the square use $(\operatorname{Re}z)^2=(|z|^2+\operatorname{Re}(z^2))/2$. Only the equal-index differences have zero frequency. With $M=\sum_j w_j^2/2$ the check gives $12575<M<12576$ and

$$
\left|\sum_{n\in I} a_n^2-NM\right|
\le\sum_{j,k}\frac{w_jw_k}{D(t_j+t_k)}
+\sum_{j\ne k}\frac{w_jw_k}{D(t_j-t_k)}<84845412.
$$

The average of the derivative tends to zero and its mean square stays positive. Every 32768 consecutive indices include values above 20 and below −20. Indeed the block mean square exceeds 9985. If all values were at least −20, the bound $x^2\le248x+5360$ on $[-20,268]$ would contradict the sum estimate. Apply the same proof to the negative sequence. These inequalities use only the moduli of the weights, so they also hold after arbitrary phase shifts.

## Finite resonance check

For the 29 supplied group angles enumerate all signed integer combinations of length at most five, measured by the sum of absolute coefficients. The count is $\sum_{j=0}^5 2^j {29\choose j}{5\choose j}=6009091$. Sort the residues on the turn grid, including the wraparound. The least separation is 1090834 units. Subtract ten units for the two input errors. Every nonzero combination of length at most ten splits into the difference of two distinct tested vectors. Thus its distance from an integer is at least $1090824/10^{17}$. This statement allows mixing within the repeated group. It gives no test at higher orders.

## Reproduction and limits

Use Python 3.12 from the repository root. The [standalone calculation](../../../checks/returns.py) uses only the standard library. Run `python -B checks/returns.py` and compare with [returns.json](../../../checks/returns.json). The table endpoints are integers in units of 10⁻⁸. For a combined check use `python -B checks/verify.py` with the [project dependencies](../../../requirements.txt). Expect `PASS: EV-ST-013 conditional timing bounds match returns.json`. Cite this record and the [exact checkout](../../../CITATION.md).

The standalone check assumes the spectral inputs. It neither reconstructs the return matrices nor certifies the original field equations, the nonlinear remainder or the event count. The wider study obtains an eight-event nonlinear sign test at cutoff 3 and a separate finite stability window of order |d|⁻⁹ for sufficiently small amplitudes. Those statements require further hypotheses and arguments outside this excerpt. No conclusion about infinite time at fixed nonzero amplitude, a physical clock, gravitational redshift or experimental validation follows.
