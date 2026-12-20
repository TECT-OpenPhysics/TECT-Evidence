# EV-ST-026 · When does the energy test fail?

20 December 2026 · E1 · Conditional arithmetic for an internal clock test

Two clocks can agree closely even as a specified energy test fails. Here the energy is the ordinary Hamiltonian excess in two disjoint slabs, divided by the conserved total excess. It is signed. A value above one means a negative net excess outside the slabs. It is not a probability.

## Protocol

Use the geometry of [EV-ST-025](../EV-ST-025/README.md) with two equal packets in quadrature, separation index 4, shape parameter 1/2 and normalized width 3.8 on the side-16 box. Model time and amplitude have no laboratory calibration. At amplitude $10^{-13}$ the chosen test requires the two slabs together to retain at least 99 percent of total excess, each at least 45 percent, continuously from zero. The stronger test also limits the absolute net outside excess to one percent. Record all rising zeros with time tolerance $10^{-6}$.

## Inputs to the public check

These are explicit **assumptions** in the public edition. The spectral calculation and the full nonlinear remainder proof are outside this excerpt.

* Through time 8, each leading signed ratio differs from the full ratio by less than $10^{-7}$. Each single leading slab ratio has absolute second derivative below 1.53.
* On nodes spaced by 0.001 from zero through 3.367 the joint ratio exceeds 0.99003 and the individual ratios exceed 0.46. Through 0.299 the joint ratio is also below 1.00999. At 3.368 it is below 0.989946 and at 0.300 it exceeds 1.010051. These node statements concern leading ratios.
* For three spacings, assume that the leading joint ratio as a function of shape $b$ is a quadratic divided by $1+2b^2$. The following lower endpoints in millionths have upper endpoints one unit higher.

| Spacing index | Width | Time | b = 0 | b = 1/4 | b = 1/2 |
|---|---|---|---|---|---|
| 2 | 1.95 | 1 | 826693 | 884160 | 893747 |
| 3 | 2.9 | 4 | 797149 | 860707 | 936575 |
| 4 | 3.8 | 7 | 683200 | 711449 | 857776 |

* Through time 163, assume signals of the form $r\,\mathrm{Im}(e^{i\omega t}z(t))$ with real $z(0)>0.24$, $0.387259665<\omega<0.387259666$, $|z-z(0)|\le1.3\times10^{-17}$ and $|z'|\le3\times10^{-17}$. This includes the occupied isolated controls.

## What follows

A function with second derivative bounded by $M$ deviates from a chord of length $h$ by at most $Mh^2/8$. Add this allowance for the two slabs and the stated remainder. The first exit from the joint floor test is between 3.367 and 3.368. The stronger test first fails between 0.299 and 0.300.

For $x=2b$ write the numerator in the Bernstein basis $((1-x)^2,2x(1-x),x^2)$. For exact sampled ratios $a,b_m,c$, the numerator coefficients are $a,9b_m/4-a/2-3c/4,3c/2$ and the denominator coefficients are $1,1,3/2$. Take the upper endpoints with the correct signs and divide coefficient by coefficient. Positivity of the basis bounds the entire interval. Every spacing in the table has a witness below 0.94 for every shape from zero to one half.

The phase speed is at least $\omega-|z'|/(0.24-|z-z(0)|)>0$. The phase offset is at most twice the distance from the initial phasor divided by 0.24. Consequently there are ten further rising events by time 163, each less than $3\times10^{-16}$ from its nominal time. The first is after time 7. No complete return meets the continuous primary test. This is a restricted failure of the stated operating conditions. Other preparations, energy conventions and physical clocks require their own tests.

## Reproduction

    python -B checks/window.py
    python -B checks/verify.py

Expect zero complete returns meeting all primary requirements, ten timing returns, and first-exit brackets [3367,3368] and [299,300] in thousandths of model time. Changing a node bound, duration, initial phase or error estimate can invalidate the inference. This public calculation cannot check those inputs independently.

[Source](../../../checks/window.py) · [Expected output](../../../checks/window.json) · [Evidence map](../../RESEARCH-MAP.md) · [Citation](../../../CITATION.md)
