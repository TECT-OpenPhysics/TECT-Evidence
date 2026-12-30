# EV-MA-018 | Position from the structural density

30 December 2026 · Conditional E1 · [Detector](../EV-MA-013/README.md) · [Preparation](../EV-MA-016/README.md) · [Time window](../EV-MA-017/README.md) · [Map](../../RESEARCH-MAP.md)

## Measurement and result

Keep the original nonlinear EXCH evolution, side 16, cutoffs 15 and 30, charge $11008/27$, normalized momenta $(0,43/432,43/432)$ and the exact prepared curve. With $\kappa=\pi/8$ and $u=\kappa X_1$, take the volume mean

$$
D=\left\langle e^{-2iu}\sum_{j=1}^3 \|\Psi\wedge\partial_{X_j}\Psi\|^2\right\rangle,\qquad
X=-\arg(D)/(2\kappa).
$$

Use the lift near zero continued along this trajectory. A single reading is modulo eight model length units. Write $\sigma=|s|$, $T=10^{27}C$, $K_C=10^{120}e^T$, $\theta=(\Omega+s^2\Delta)t$ with the exact frequencies of EV-MA-017. For every fixed $C>0$ on the same range $0<\sigma\le1/(10K_C)$ and $|t|\le C/\sigma^2$,

$$
|\kappa X-\lambda s^2\cos\theta|\le 10^{-30} K_C^2\sigma^4.
$$

The chart coefficient $2r$ lies in $(0.003511847644,0.003511847645)$ and $\lambda$ in $(0.14436935651,0.14436935652)$. Deformation contributes $\lambda-2r$ between 0.140857508 and 0.140857509. It keeps the leading phase and increases the amplitude. The ratio lies between 41.10923 and 41.10924. This compares two readings of one state. The second harmonic is sensitive to changes of shape. Rigid motion of the whole profile does not follow.

## Conditional derivation

On this invariant support only the reservoir has nonzero transverse offsets. For the real standing order profile $F$ and the real order part $B$ of the sum of the two forced sine columns, set

$$
\lambda=\frac{\kappa^2}{D_*}\left\langle\sin(2u)(F\wedge F')\cdot(B\wedge F'+F\wedge B')\right\rangle .
$$

The standing harmonic exceeds $5.64\cdot10^{-10}$. Imaginary perturbations and real even perturbations give zero linear phase response. Inserting $-F'$ gives one by translation covariance. Alignment subtracts $2r$ from the coefficient. Restoring the angle adds it once.

Use the quadratic change $z=\xi+Q_2(\xi)$ of EV-MA-017. Its axial second coefficient evolves freely. The prescribed response contains only zero and the two signed sum frequencies, excluded from the corresponding reduced spectra. Thus this coefficient vanishes. To keep that cancellation uniformly in time one must also bound the axial fourth forcing. Offset and reflection leave just $0,\pm1,\pm2$ times the shifted sum frequency. The even zero mode uses the reduced gap. At the other frequencies the supplied full inverse bounds are 12 in the sine sector and 33 in the cosine sector before the small shift. Bounded integration controls the quartic term. The remaining axial forcing is bounded by $48\cdot10^{23}\sigma^2\|z_0\|+10^{68}K_C\sigma^6$. Gronwall, restoration of the level graph and the logarithm of the nonzero harmonic give the estimate above. This uses the smaller axial bound from EV-MA-017 throughout.

At $C=1/20$ and the selected unshifted returns in EV-MA-017 the angular displacement is below $-0.288s^2$. It remains bounded by a constant times $s^2$ on each such window. The amplitude threshold is extremely small. No infinite-time conclusion, continuum limit or measured physical displacement is asserted.

## Reproduction boundary

Run `python -I -B checks/harmonic18.py`, compare [expected output](../../../checks/harmonic18.json) and run `python -B checks/verify.py`. The exact synthetic controls return 0, 1, 2 and 0 for zero, translation, shape and cancellation. The public calculation enumerates axial labels and checks interval and error arithmetic. It takes both response intervals, the standing harmonic, spectral bounds and analytic estimates as inputs. It does not reconstruct the EXCH profile, solve the response systems or certify the flow independently. Reopen on a changed initial state, lost spectral separation, missing feedback or failed detector bound.
