# EV-MA-007 | No exponential mode on the descending sheet

29 December 2026 · Conditional E1 · [Energy descent](../EV-MA-006/README.md) · [Evidence map](../../RESEARCH-MAP.md)

**The direction that lowers energy at K = 15 remains bounded under linearized evolution.** The same bound, with a finite constant independent of time and initial direction, holds for every derivative of a curve on the exact charge and three-momentum level. This statement uses the finite Hessian bounds below as inputs. The public check reproduces the mode count and algebra diagnostics. It does not recompute those bounds.

## Which perturbations qualify?

Use the same regularized EXCH standing sheet as EV-MA-006, periodic side 16, radii 15 and 30, charge $11008/27$, mean index momenta $(0,43/432,43/432)$ and original canonical time. Write $n=(k,b+i,b+j)$ for field weight $b=1$ (three components) or $2$ (reservoir). The sheet has only transverse offset $q=(i,j)=0$. With volume means, charge and momentum use weights $b/2$ and $n_a/2$ on squared Fourier amplitudes.

Put $F=(\nabla\bar Q,\nabla p_x)$ at the sheet. Its two columns are independent axial vectors. A first variation $v$ is feasible precisely when

$$
 F^Tv=0,\qquad \sum i\|v_{b,n}\|^2=\sum j\|v_{b,n}\|^2=0 .
$$

The two quadratic conditions are the first nontrivial terms of the exact transverse constraints. Conversely add a correction in the range of $F$ to the straight perturbation. The implicit function theorem solves the charge and axial equations with derivative matrix $F^TF$ and correction of order two. It leaves the other two balances unchanged.

## Conditional proof

Remove the orthogonal weighted phase rotation of the relative equilibrium. The generator in this frame is $A=JL$, with $J=-\mathrm i$ and $L=(\bar H-\mu\bar Q)''$. No time scale changes. In each transverse pair use $(u_q,\overline{u_{-q}})$ and let $D$ have signs $+1,-1$ on the respective retained rows. Compensated transverse translation symmetry separates the unordered pairs. Reflection and the compensated half-period shift split each into four sectors. The generator is $-\mathrm i DH$ for the Hermitian paired Hessian $H$.

For $m=i^2+j^2>0$ set $\alpha=(i+j)/100$ if $m<16$ and zero otherwise. A positive $G=H-\alpha D$ gives

$$
 G^{1/2}(-\mathrm i DH)G^{-1/2}=-\mathrm i(G^{1/2}DG^{1/2}+\alpha I).
$$

The right side is skew-Hermitian, so $z^*Gz$ is conserved. These pairwise weights work in the separated linear equations. Using the small-offset rule everywhere would give a negative diagonal at reservoir label $(0,30,30)$, since the [unit price](../EV-MA-006/README.md) is below $56/100$.

The transverse input is $G>10^{-3}I$. It comes from 88 small matrices and 16 endpoint comparisons. For larger offsets, $m-2|i+j|\ge4$ and $m\le2048$. In the order dispersion $d(x)=.4740336473-.9252754126x+x^2$, the shifted argument is at least $(\pi/8)^2(k^2+6)$ where $d$ is increasing. Replace it by this lower endpoint on both sides. The two real and imaginary comparison matrices in each sector are then affine in $m$. Positivity at 16 and 2048 suffices by convexity and restriction to retained rows. The reservoir has no dispersion.

On the axial space write $p=\nabla p_x$, $N=JF$, $B=L+pp^T$ and $S=B+NN^T$. Symmetry gives $LN=0$ and $F^TN=0$. The axial input is $S>10^{-3}I$ over eight real sectors. Thus $B$ is nonnegative with kernel exactly the range of $N$. Set $Y=S^{-1}F$. Then $BY=F$. For $\dot w=JLw$, $F^Tw=0$ persists and

$$
 w^TBw+\|Y^T(-J)w\|^2
$$

is conserved. Indeed $w^TBw=w^TLw$, and the derivative of the second term's vector is $Y^TLw=0$. On $N$ that vector map has invertible matrix $Y^TF$. Thus the form controls even the neutral coordinates. Combining the finitely many positive forms proves the bound at all real times. This gives no finite-amplitude stability theorem, cutoff limit, physical inertia or observational evidence.

## Reproduce the public subset

Run `python -I -B checks/linear.py` and `python -B checks/verify.py` at this edition. The [script](../../../checks/linear.py) counts the physical boxes, including one-sided masks. Expect [632708 real coordinates](../../../checks/linear.json) with 308 axial coordinates and 8384 transverse blocks. Two illustrative indefinite matrices give discriminants 12 and −4 for $DH$. Only the second example grows exponentially. A synthetic imbalance check tests shared compensation. Neither example is a measured or computed EXCH mode. The stationary solver and interval proof computations are outside this public subset.
