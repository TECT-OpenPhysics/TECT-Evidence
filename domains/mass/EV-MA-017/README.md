# EV-MA-017 | A uniform phase approximation for the actual angle

30 December 2026 · Conditional E1 · [Same preparation](../EV-MA-016/README.md) · [Cubic divisions](../EV-MA-014/README.md) · [Map](../../RESEARCH-MAP.md)

## Result

Keep the exact charge root and both second-order responses of EV-MA-016, side 16, cutoffs 15 and 30, normalized charge $43/432$ and normalized momenta $(0,43/432,43/432)$. Use the original nonlinear time evolution and the same uncorrected local translation angle with a continuous lift. With $\sigma=|s|$, for each fixed $C>0$ put $K_C=10^{120}\exp(10^{27}C)$ and $D_C=10^{80}(1+C)K_C^2$.

$$
|\alpha(t;s)-2rs^2\cos((\Omega+s^2\Delta)t)|\le D_C\sigma^4,
\qquad |t|\le C/\sigma^2,\quad 0<\sigma\le 1/(10K_C).
$$

Here $\Omega=a+b$, $\Delta=\delta_E+\delta_O$ and $r$ are the exact earlier coefficients. Their intervals are $(0.786874836,0.786874837)$, $(67.339612897,67.339612898)$ and $(0.001755923,0.001755924)$ respectively. Substituting rounded frequencies can spoil a long-time estimate. The sufficient amplitude threshold is extremely small.

## Conditional argument

Compensated translation symmetry restricts the packet to axial offset zero and reservoir offsets $\pm q$ with $q=(20,0)$. Translation by $\pi/20$ in the first transverse angle flips only the latter. Split the aligned shape as $\xi=x+y$ with $x$ axial. Use the quadratic shape change $z=\xi+Q_2(\xi)$ solving $dQ_2[A\xi]-AQ_2=-H_2$. The shape divisor in EV-MA-014 exceeds $10^{-9}$. Thus $\dot z=Az+\mathcal G(\xi)$ starts at cubic nonlinear order. At fixed time this change adds only bounded terms to the third coefficient on the chosen preparation.

Write $V_s$ for the unit-amplitude two-line field with phases $(a+s^2\delta_E)t,(b+s^2\delta_O)t$. In the $q$ column each phase index $(i,j)$ satisfies $i-j=1$. Its frequency at zero amplitude is $a+j\Omega$, which identifies the index uniquely. Thus the secular projections in EV-MA-016 identify the cubic resonant forcing on the whole phase torus. They equal the phase derivative correction in $sV_s$. Every other cubic integral propagated by the linear flow is bounded by a constant times $\sigma^3$ using the supplied local gaps.

Up to first exit from $\|\xi\|\le4\sigma$, the axial nonlinear forcing is $O(\sigma^2\|x\|+\sigma^4)$. The bounded linear group and Gronwall give $\|x\|=O_C(\sigma^2)$. The transverse cubic has zero or two axial factors, and the transverse quartic has at least one axial factor. Their feedback beyond the pure transverse cubic is therefore $O_C(\sigma^5)$. Also the transverse coordinate change is $O_C(\sigma^3)$. A second Gronwall estimate on the integrated error gives $\|y-sV_s\|=O_C(\sigma^3)$, closing the first-exit estimate.

In the derivative of $\alpha-P_2-P_3$, the quartic evaluated on $sV_s$ has only the two harmonics at $\pm(\Omega+s^2\Delta)$ by reflection and transverse offset. Its integral is uniformly $O(s^4)$. A single axial insertion in the quartic and a purely transverse quintic vanish. The remaining derivative is $O_C(s^6)$. Restoring the endpoints gives the stated leading cosine.

## Comparison and limits

At $C=1/20$ take $t_s=2\pi n_s/\Omega$ where $n_s$ is the nearest integer to $\Omega/(2\Delta s^2)$. The unshifted expression gives zero displacement. The actual displacement is $-4rs^2+O_C(s^4)$ and is less than $-0.007s^2$ if $0<\sigma\le10^{-45}/((1+C)K_C)$. No permanent drift, fixed-amplitude infinite-time result, raw density prediction or physical observation follows.

Run `python -I -B checks/phase_window.py` and compare [expected output](../../../checks/phase_window.json). Then run `python -B checks/verify.py`. The checks enumerate phase labels and test rational budget inequalities and the return contrast. The input spectral gaps, matrix inverse bounds, Taylor projections and analytic majorants are conditional. Reopen on a changed projection, missed resonance or invalid bound.
