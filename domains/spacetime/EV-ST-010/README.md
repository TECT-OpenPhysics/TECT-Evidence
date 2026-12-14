# The Wisconsin gradient and a limit on clock identification

**EV-ST-010 · 2026-12-14 · E1 conditional mathematics with a retrospective data check**

A reconstruction of the Wisconsin clock experiment recovers the published slope. The weak-field prediction agrees with it. For the exchange model we can compute internal rates, but we cannot identify the measured frequency from the model and its conserved totals alone.

## Reproduce the data check

Use [Zheng et al. (2023)](https://doi.org/10.1038/s41467-023-40629-8), [the authors' methods and supplementary notes](https://arxiv.org/abs/2207.07145v2) and [Zenodo 8184043, version 1](https://doi.org/10.5281/zenodo.8184043). Save the four unmodified files Fig1.csv through Fig4.csv together. The public repository contains no copies of them. Use Python 3.12 with SymPy 1.14 for the symbolic part. Run these commands from the repository root, replacing DATA with the folder of tables.

~~~sh
python -B checks/clock.py DATA
python -B checks/pair.py
python -B checks/verify.py --data DATA
~~~

The [clock calculation](../../../checks/clock.py) checks the four published MD5 values and uses decimal arithmetic with a rational cross-check. The [symbolic test](../../../checks/pair.py) checks exact identities. The last command should report that the four processed tables match [the expected result](../../../checks/ev-st-010.json). Without the data argument the verifier checks only the prior algebra, the two-mode identities, the reference and the printed budget. It reports that the table check was skipped.

## Measurement and reference

Number the five ensembles from top to bottom. Take lower minus upper fractional frequency at positive vertical separation. Use the fourteen corrected Fig. 3a run slopes $b_i$ with errors $s_i$. In units of $10^{-19}$ per centimetre, the weighted estimate and its uncertainty are

$$
w_i=s_i^{-2}, \quad W=\sum w_i, \quad \hat b=\sum w_i b_i/W=-12.362409,
\qquad X=\sum w_i(b_i-\hat b)^2/13=1.161569 .
$$

| Quantity | Value | Role |
|---|---:|---|
| Nominal standard error | 0.680959 | Before the dispersion correction |
| Statistical error | 0.733911 | Square root of X divided by the square root of W |
| Systematic uncertainty | 2.5 | Published input, included once |
| Combined uncertainty | 2.605499 | Quadrature of scaled statistical and supplied systematic terms |
| Weak-field reference | −10.907308 | Calculated from laboratory acceleration and the speed of light |
| Difference divided by combined uncertainty | −0.558473 | Descriptive comparison, dimensionless |

The nominal statistical value and the corresponding total of 2.5911 omit the dispersion correction. Use the scaled values when reproducing the paper. The reference is $g\,10^{17}/c^2$ in these units, from independently measured $g=-9.803$ m per second squared and exact SI $c=299792458$ m per second. Reversing the frequency subtraction alone reverses the sign. This weak-field law enters only the reference calculation.

The Fig. 2a free-intercept fit gives −0.6868 in units of $10^{-19}$ per 100 atoms for the chosen pair. The Fig. 2b–e fits are diagonal-weight sensitivity checks. Fig. 2e uses the final three columns despite duplicated labels. No fit reconstructs all shot-level corrections, shared-clock covariance or apparatus calibration. Fig. 3b and Fig. 4 reuse observations. The reported uncertainty budget is an input. These calculations cannot independently validate the experiment.

## A restricted zero and a counterexample

Use the [finite exchange equations](../EV-ST-009/README.md#setting). Here $K\ge1$, and the weighted global phase multiplies the two fields by $e^{i\beta}$ and $e^{2i\beta}$. Assume smooth translation-equivariant dynamics. Suppose translating a preparation by any displacement is equivalent to one constant weighted phase rotation. Uniqueness preserves that relation over time. A common rate rule on translated histories invariant under that rotation gives equal rates wherever defined. A comparison that vanishes on equal rates therefore has zero contrast. A stationary readout may provide no clock events at all.

This covers a phase-locked plane $(\sqrt t\,\alpha v,w\alpha^2)$ with $v$ a real unit vector and $\alpha=e^{iq\cdot\theta}$, $q=(1,1,1)$, $\theta=2\pi x/16$. For the example assume the order gradient on this plane is $\Lambda\Psi$ for real $\Lambda$, and $\epsilon,w,t>0$. The public calculation assumes this plane and gradient. It does not prove global minimality for a particular order energy.

Keep the same order field. For $s=\pm1$, $0<b\le1$, $a=\sqrt{1-b^2}$, put $z=x_3$ and $k=2\pi/16$. Choose

$$
\chi_s=w\alpha^2 h_s,\qquad h_s=a+s i b e^{-ikz}.
$$

The two reservoir modes lie in the doubled mask. The order equation sees modes $q$ and $q-e_3$ at the initial time. With spatial averages, $|h_s|^2=1+2sab\sin(kz)$, so its mean is one and its fourth moment is $\langle |h_s|^4\rangle=1+2a^2b^2$. The coupling uses $\langle\Re h_s\rangle=a$. Both signs keep the plane charge and have identical energy excess per volume $\epsilon wt(1-a)+w^4a^2b^2/2$, tending to zero as $b$ tends to zero.

For $p=v^T\Psi$ use the internal rate $\Omega=-\Im(\dot p/p)$ where $p\ne0$. The projected order equation gives exactly

$$
\Omega_s(z,0)=\Lambda-2\epsilon w(a+s b\sin(kz)),\qquad
\partial_z\Omega_s(0,0)=-2s\epsilon w b k .
$$

For $b=4/5$ the slopes divided by $\epsilon w k$ are $8/5$ and $-8/5$. At $b=1$ both densities are even spatially constant. The signs differ by a translation and global phase relative to fixed probes. Thus a spatial preparation matters even at the same energy and charge.

For any fixed five sites with increasing $z$ in $[0,4)$ the initial pair differences have opposite strict signs between the two preparations. By continuity all five denominators stay nonzero for a short interval. If $M$ bounds the absolute time derivative of the rates there, averaging over duration $T$ changes any pair difference by at most $MT$. Taking this below the smallest initial pair magnitude preserves the signs. The interval can depend on the parameters and sites.

## What remains unresolved

The rate is a phase derivative in model units. A common time unit cancels from a fractional comparison. An undetermined length per coordinate still changes the gradient per centimetre. The equations and two totals do not fix a terrestrial source and orientation, an atomic transition, a density preparation or a calibrated transfer protocol. The zero result is restricted to the stated symmetry and measurement assumptions. This leaves a physical EXCH prediction undecided and does not refute the model as a whole.

[Research map](../../RESEARCH-MAP.md) · [Evidence levels](../../../METHOD.md) · [Citation guide](../../../CITATION.md)
