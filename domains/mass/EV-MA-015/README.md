# EV-MA-015 | Quartic axial resonance on the four exact levels

30 December 2026 · Conditional E1 · [Cubic calculation](../EV-MA-014/README.md) · [Measured position](../EV-MA-013/README.md) · [Map](../../RESEARCH-MAP.md)

## Decision

The corrected angular velocity has no resonant term at degree four. This holds on the larger linear slice before restricting it to the transverse momentum cone. The conclusion includes arbitrary admissible initial parities about the specified standing orbit. The instantaneous response of EV-MA-013 remains possible.

Use the original EXCH time and Hamiltonian, side 16, cutoffs 15 and 30, total charge $11008/27$, and normalized momenta $(0,43/432,43/432)$. Set $\kappa=\pi/8$. Keep the previous rotation and translation chart, aligned norm $u$ and the continuous density position $\kappa X=\alpha+f(\xi)$.

## Complete degree-four rate

Use the notation of [EV-MA-014](../EV-MA-014/README.md), with $S=RN_1$, $L=F(F^TF)^{-1}$ and $C_j=J\nabla E_{j+1}$. Evaluate at $\xi$ unless indicated. The exact graph is $w=\xi-Lm(w)$. Thus $w_2=-Lm(\xi)$ and $w_3=-Ldm[w_2]$. The correction has only zero transverse offset. The two remaining levels impose $\sum q\|\xi_{b,n}\|^2=0$ with $q=(n_y-b,n_z-b)$ and field weight $b=1,2$.

Matching coefficients in the moving chart and applying the chain rule gives

$$
\begin{aligned}
H_3&=\Pi(Aw_3+dC_2[w_2]+C_3-N_1(\xi)B_2),\\
B_4&=dB_2[w_3]+B_2(w_2)+R(dC_3[w_2]+C_4)\\
&\quad-S(\xi)B_3-S(w_2)B_2,\\
F_4&=(B_4)_2-dP_2[H_3]-dP_3[H_2].
\end{aligned}
$$

Here $F_4$ is the quartic part of $\partial_t(\alpha-P_2-P_3)$. The term $RAw_4$ already enters through the two occurrences of $B_2$ in $B_4$. The generator products include both angular velocities.

## Why no allowed sum vanishes

For sector $h=2e+l$, the half shift with phase has character $(-1)^{e+1}$ and reflection has character $(-1)^l$. The total transverse offset must vanish and the bitwise exclusive or of the four sectors must be 1. Reversing the right pair changes the frequency test to a difference of two pair sums. No earlier shape weight is used.

For four order-bearing offsets each coordinate has magnitude at most 16. For scalars $a+b+c+d=0$ the three absolute pair sums $|a+b|,|a+c|,|a+d|$ add to twice the maximum magnitude. At most one pairing per coordinate exceeds 16, leaving a common pairing in both coordinates. Axis interchange and simultaneous reversal reduce the search to 289 pair sums. When any leg has only reservoir rows, the initial search drops offset matching and restores it on near candidates.

| Search | Center products covered | Close comparisons with spatial support | Smallest supported slack |
|---|---:|---:|---:|
| All four order-bearing | 25,630,574,673,429,862 | 268 | 8 |
| At least one reservoir-only | 63,247,021,949,611,806 | 689 | 18 |

The counts include repetitions and extra choices in the enlarged search. The grid unit is $10^{-18}$ in inverse model time. The cyclic guard of 4096 units gives a floor of 4065 outside the screen after subtracting four radii at most eight. Lifting all 1947 residue matches gives 1906 close signed comparisons. Of these, 957 admit the required spatial indices. Even the larger search has strictly positive slack, with lower bound five. The smallest supported witness has offsets $(0,7),(7,-12),(-9,-4),(2,9)$ and sectors $(2,2,2,3)$. Its center difference is 14 units and the radii cost six. Support alone does not certify a nonzero coupling.

## Means and limits

The separation gives a real primitive $dP_4[A\xi]=F_4$. Taking the fourth Taylor coefficient at fixed time along any admissible smooth curve, the velocity of $\alpha-P_2-P_3$ has average $O(1/T)$ because its integral is a bounded endpoint difference. The bounded second variation from EV-MA-014 gives the same result for $\alpha-P_2$.

For $u\le10^{-23}$ the corrected rate after all three primitives is bounded by $2.33\,10^{68}u^5$. Let $\epsilon=u(0)>0$ and $(22000/7)\epsilon\le10^{-23}$. The [shape window](../EV-MA-012/README.md) yields

$$
|\Delta\alpha|/\kappa\le\min(13\epsilon,4.93\,10^{29}\epsilon^2)
\quad\text{for}\quad |t|\le1.68\,10^{-56}\epsilon^{-3}.
$$

The quadratic bound improves the previous one only below $13/(4.93\,10^{29})$. The density endpoint $f$ can still be of first order. No conclusion of permanent pinning, an inverse-fourth-power time window, an unseparated fourth Taylor average, a continuum theory or physical inertia follows.

## Reproduction boundary

Run `python -I -B checks/quartets.py` and `python -B checks/verify.py`. Compare [the expected output](../../../checks/quartets.json). The public check reconstructs the geometry, counts products, tests guard boundaries and a scalar expansion, and checks representative gaps and rational bounds. The global spectral search, support minima and upstream norm estimates are inputs. Reopen if a mask, character, interval, graph term or remainder is invalid.
