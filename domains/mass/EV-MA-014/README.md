# EV-MA-014 | Cubic axial motion at zero total axial momentum

30 December 2026 · Conditional E1 · [Position and quadratic correction](../EV-MA-013/README.md) · [Time estimate](../EV-MA-012/README.md) · [Map](../../RESEARCH-MAP.md)

## Decision

The cubic rate left by the quadratic axial correction has no resonant component in the specified finite model. The cubic velocity coefficient of the chart angle also has zero ordinary time average. For the full measured position, a separate nonlinear bound excludes a nonzero cubic mean on the inverse-cube time scale in the small-amplitude limit.

Keep the side-16 torus, cutoffs 15 and 30, charge $11008/27$, normalized momenta $(0,43/432,43/432)$ and original EXCH time. Use the standing profile and the mean Fourier norm of the preceding records. Write $\kappa=\pi/8$. In the common slice the continuous position from the second harmonic of the full wedge density satisfies $\kappa X=\alpha+f(\xi)$ with $|f|\le550000u$, where $u$ is the aligned norm. A single reading is modulo eight model length units.

## Which terms must be tested?

Let $\dot\xi=A\xi+H_2+O(u^3)$, $\dot\alpha=b_2+b_3+O(u^4)$ and $dP_2[A\xi]=b_2$. Subscripts give homogeneous degrees. The angular cubic to test is

$$
F_3=b_3-dP_2[H_2].
$$

To specify the expansion, denote the two regular level gradients by the columns of $F$, the two chart rows by $R$, the group generators at the standing orbit by $N$, and their linear increment by $N_1$. Write $RA=D_0F^T$, $RN=I$, $m=(\bar Q,p_x)$ for the quadratic levels, $\Pi$ for orthogonal projection to the linear slice and $C_j=J\nabla E_{j+1}$ for the original rotating Hamiltonian terms. With $w_2=-F(F^TF)^{-1}m(\xi)$ use

$$
\begin{aligned}
H_2&=\Pi(Aw_2+C_2(\xi)),\\
B_2&=-D_0m+RC_2,\qquad b_j=(B_j)_2,\\
B_3&=dB_2(\xi)[w_2]+RC_3(\xi)-RN_1(\xi)B_2(\xi).
\end{aligned}
$$

The last product retains both angles. The two transverse balances remain exact because the graph correction has zero offset.

## Two frequency tests

For each leg put $h=2e+l$ with order parity $e$ and sine bit $l$. Combined half shift and phase give sign $(-1)^{e+1}$, reflection gives $(-1)^l$. Require zero total transverse offset. The rate is reflection odd, so the three sector indices have bitwise exclusive or 3. Pairing the shape forcing with a reversed output instead gives 2. Keep zero weights, the axis and unequal masks. The two auxiliary planes are removed as in EV-MA-013.

| Test | Center products after symmetry reduction | Certified lower bound for the absolute signed sum |
|---|---:|---:|
| Angular drift | 292,151,625,621 | $2.212847065\,10^{-9}$ |
| Shape forcing | 292,159,868,320 | $1.058426400\,10^{-9}$ |

Each test covers 79,214 offset classes and 16 sector choices per class. The closest representatives have offsets $(16,15),(-5,-3),(-11,-12)$. All three earlier shape weights vanish. The [weighted shape scan](../EV-MA-009/README.md) alone cannot establish either global bound.

The first separation gives a real cubic primitive $dP_3[A\xi]=F_3$. For any admissible smooth preparation the corrected cubic coefficient integrates to a bounded endpoint difference. The second separation bounds the second shape variation by eliminating resonant quadratic forcing. Thus the cubic coefficient of $P_2$ is bounded too. Taking the coefficient at fixed time first, the cubic rate average of the chart angle is $O(1/T)$.

## The measured displacement

On the same ball, $|\partial_t(\alpha-P_2-P_3)|\le2.33\,10^{42}u^4$. With initial norm $\epsilon>0$, $r=(22000/7)\epsilon\le10^{-23}$ and $|t|\le1.68\,10^{-56}\epsilon^{-3}$,

$$
|\Delta\alpha|/\kappa<13\epsilon,\qquad
|\Delta X|<8.81\,10^9\epsilon .
$$

At $T=c\epsilon^{-3}$ for a fixed positive $c\le1.68\,10^{-56}$ the measured mean velocity is $O_c(\epsilon^4)$. Bounded detector changes need not have bounded third Taylor coefficients at large time. No claim is made for the unseparated third Taylor coefficient of the raw detector, infinite time at fixed amplitude, a continuum limit or physical inertia.

## Replay and limits

Run `python -I -B checks/triads.py` and `python -B checks/verify.py`. Compare with [the expected output](../../../checks/triads.json). The public calculation reconstructs offset and dimension counts, checks representative enclosures and verifies the rational remainder estimates. The signed global minima, profile, group and derivative estimates are inputs. The calculation does not independently reproduce the full signed searches. Reopen if a physical sector was omitted, an interval reaches zero, or the moving chart, level corrections or time estimate fail.
