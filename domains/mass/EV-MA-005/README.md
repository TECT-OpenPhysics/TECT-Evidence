# EV-MA-005 | Exact constraint balance does not imply energy descent

27 December 2026 · E1 · [Earlier finite cutoff comparison](../EV-MA-004/README.md) · [Map](../../RESEARCH-MAP.md)

**The negative low transverse directions can be balanced by high reservoir modes while preserving all four conserved quantities exactly. Under the reported normal certificate, the resulting curves increase energy locally.** This is a finite conditional mathematical obstruction, not an experimental or global-minimum claim.

## Assumed finite setting

Keep the periodic side-16 box, order radius $K=6,7$, reservoir radius $2K$, field charge weights $t=1,2$, mean charge $Q_*=43/432$ and index momenta $(p_x,p_y,p_z)=(0,Q_*,Q_*)$. Write a Fourier label $(k,t+i,t+j)$ in stripped transverse offsets. In the weighted Fourier norm,
$$
 Q=\tfrac12\sum t|u|^2,\quad p_j=\tfrac12\sum n_j|u|^2,\quad
 B_y=Q-p_y=-\tfrac12\sum i|u|^2,\quad
 B_z=Q-p_z=-\tfrac12\sum j|u|^2.
$$
Assume the previously reported sheet is a critical point of $E=\bar H-\mu Q$, and that
$\mathcal L=E+.01(B_y+B_z)+p_x^2/2$ has normal Hessian gap $10^{-3}$ modulo phase and axial translation. The sheet has stripped offset zero. The negative bare transverse subspaces are the reported odd sine pairs $(-2,-2),(-2,0),(0,-2)$; their axial squared weights are reflection symmetric. These certified inputs are assumptions in this public excerpt, not new verified stationary roots.

## Exact balancing construction

Within each of the three negative pairs let $S_l$ be the squared norm on the negative representative minus that on the opposite offset. Since the low bare form is negative and the tilted normal form is positive, $S_l>0$ for a nonzero component. Put $L=2K-2$. Add pure reservoir modes with labels
$$
 (0,2K,2K),\quad(0,2K,2),\quad(0,2,2K)
$$
and squared amplitudes $2S_l/L$, respectively. Both transverse weighted sums cancel exactly; axial momentum vanishes by sine parity and the high modes have axial index zero. If $h$ is the combined direction, its support is disjoint from the standing sheet $U_*$. Hence
$$
 U(\tau)=\sqrt{1-\tau^2Q(h)/Q_*}\,U_*+\tau h
$$
preserves $Q_*,0,Q_*,Q_*$ identically, for sufficiently small real $\tau$.

## Energy obstruction

In the exact conserved level $\Delta\mathcal L=\Delta\bar H$. Since $\mathcal L$ is stationary and strictly positive on the orbit normal, the nonlinear energy change for any fixed nonzero such $h$ has positive leading term $\frac12\tau^2 D^2\mathcal L[h,h]$. Thus the actual sufficiently small curve rises in energy, not merely its linearized approximation. The full normal bound gives the stronger strict local minimum modulo symmetry, without requiring independent transverse constraint gradients.

More explicitly, write $d=D^2(B_y+B_z)[v,v]>0$ for the low direction $v$; $D^2E[v,v]\ge .001\|v\|^2-.01d$. For the pure high reservoir combination $w$ the reported bare diagonal is $h_0$, and $d\le2L\|w\|^2$. The paired transverse decomposition eliminates low-high mixed terms. The two reported old-tilt corner intervals, $[-.010840309650712,-.010840309650711]$ at $K=6$ and $[-.090839469723939,-.090839469723938]$ at $K=7$, are values of $h_0-.02(2L)$. Rational addition and division give $h_0/(2L)-.01>0$ in both cases (more than .009457984517464 and .006215022094835, respectively). Therefore the compensating high energy cost exceeds the maximum permitted low gain in this class.

## Reproduce and interpret

Run the [standalone exact algebra](../../../checks/feasible.py), compare its output with [the expected rational values](../../../checks/feasible.json), and run the shared [public checker](../../../checks/verify.py). This reproduces the pair balances, an illustrative rational four-constraint example and the compensation inequalities **conditional on the reported inputs**. The example is not a numerical eigenvector calculation. The complete original EXCH solver, stationary profile proof and PDF are not part of this public excerpt. No independent review, continuum theorem, stability outside the stated neighborhood or physical mass is established. The failure of the earlier auxiliary tilt alone is not a descent or instability proof.
