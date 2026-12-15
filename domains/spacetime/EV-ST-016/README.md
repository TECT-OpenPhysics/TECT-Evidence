# EV-ST-016 · Motion and return at zero axial momentum

**E1 · Conditional argument and symbolic controls · 15 December 2026**

A stationary pattern can have internal components carrying opposite momenta. Then zero total momentum can coexist with a moving reading. This excerpt explains how to distinguish an oscillation, a secular displacement and a return near the initial position. It builds on [the directional detector](../EV-ST-014/README.md) and [the translation coordinate](../EV-ST-015/README.md).

## A conditional bound for general small data

Suppose a smooth finite Hamiltonian system admits a local moving frame on a fixed charge and zero axial momentum level. Assume a uniform orbital bound $\|u(t)\|\le C d$ for all time, where $d$ measures initial distance to the reference orbit. In the frame assume

$$
\dot u=Y(u)=Au+O(\|u\|^2),\qquad
\dot\alpha=b(u)=O(\|u\|^2).
$$

Take a diagonalizable $A$ with imaginary spectrum and write its modal factors as $\exp(-i\omega_j t)$. Suppose the vector field respects two transverse translations, a half-period symmetry and axial reflection. The velocity is invariant under the first three operations and odd under reflection. A monomial in this velocity must have zero total transverse index, positive product of half-period signs and negative product of reflection signs.

Assume every allowed signed frequency sum at degrees two through four is nonzero, counting conjugates with opposite frequencies. For each degree $n$ in turn, take the degree-$n$ terms of

$$
b-D(C_2+\cdots+C_{n-1})Y .
$$

Divide each monomial coefficient by $-i$ times its frequency sum. This defines a real polynomial $C_n$ after conjugate terms are combined. The subtraction preserves the symmetry rules. With $C=C_2+C_3+C_4$, we have $C=O(d^2)$ and the derivative of $\alpha-C(u)$ is $O(d^5)$. Consequently

$$
|\alpha(t)-\alpha(0)|\le C_0(d^2+d^5|t|).
$$

For an observed position that differs from the frame coordinate by $O(d)$, the corresponding bound is $C_1(d+d^5|t|)$. A finite-time bound that grows with time leaves indefinite pinning unresolved.

## An oscillatory test

Let $e,o$ be real, mean-square normalized even and odd profiles of distinct modal frequencies $a<b$. Suppose the leading extra field is

$$
r(e\exp(-iat)+i o\exp(-ibt)).
$$

For the momentum convention $\frac12\langle\bar h(-i\partial_x)h\rangle$, its leading momentum is $r^2 c\cos((b-a)t)$ where $c=\langle e\,o'\rangle$. The axial background must account for the opposite momentum. If the velocity projection multiplies this background momentum by $1/\sigma$, with $\sigma\ne0$, the leading angle change is

$$
-\frac{c r^2}{\sigma(b-a)}\sin((b-a)t).
$$

A full nonlinear return requires its own proof. Suppose the reduced trajectory after a half-return $T$ equals its reflection followed by an internal phase, the dynamics commute with both operations, and velocity is insensitive to this phase. Velocity reverses after each $T$ and integrates to zero over $2T$. The check below verifies the two determinant identities for phase adjustment and radial conservation in such a construction. The existence of the orbit is outside the script.

## A phase-independent test

For real vectors $A,B$, use $F=A\cos x+B\cos 3x$ with $M=A\wedge B\ne0$. Define $W=|F\wedge F'|^2$ and the position $\ell=\arg\langle W e^{2ix}\rangle/2$ modulo $\pi$. Translation adds the shift angle. For a variation $J\sin x+K\sin 3x$ form the four scalar products of $M/|M|^2$ with

$$
(A\wedge J,\ A\wedge K,\ B\wedge J,\ B\wedge K).
$$

The first variation of the position pairs these numbers with $(-1,0,-1,-3)$. For the difference of readings at $\pi/4$ and $-\pi/4$, divided by $2|M|^2$, the weights are $(-4,4,-4,-12)$. A pure shift gives 1 and 16 respectively. A changing reading may include deformation. It is useful to compare the two tests.

## What a return establishes

Suppose an analytic flow on a connected regular level neighborhood preserves a finite smooth positive measure. Let the second moment $m=\langle W e^{2ix}\rangle$ be analytic and nonzero there. If $\operatorname{Im}(m(t_0)\overline{m(0)})$ is nonzero for even one preparation at a fixed time, it is nonzero almost everywhere. Indeed each zero lies on a regular zero set of some derivative by analyticity and connectedness. A countable collection of such hypersurface pieces suffices.

For any open set, the subset that never returns under the time-one map has disjoint forward images and therefore measure zero. Apply this observation to last visits and a countable base. Almost every state recurs arbitrarily close to itself. Continuity then gives arbitrarily late visits near the changed reading as well. The distance between readings depends on the state. This argument cannot exclude winding around the position circle.

## A limitation of the frequency test

For a one-sided transverse block consisting of a compressed multiplication operator on Fourier indices from $-6$ to $6$, assume the multiplier is even and has period $\pi$. Each diagonal entry is its mean. The seven even-index eigenfrequencies and six odd-index eigenfrequencies satisfy an exact trace relation. Six times the first sum equals seven times the second. A product using the first group to power six and conjugates of the second to power seven has degree 84. The transverse indices cancel, its half-shift sign is positive, and its reflection sign is negative because each group contains three sine modes. This conditional example precludes an automatic all-order extension. It gives no nonzero transport coefficient.

## Reproduction and scope

From the root of the [same public edition](../../../CITATION.md) run

    python -B checks/reversal.py
    python -B checks/verify.py

The [symbolic source](../../../checks/reversal.py) checks the conditional reversal, Jacobian signs, a primitive, Fourier weights and trace counts against [reversal.json](../../../checks/reversal.json). Expect zero full-turn displacement, translation controls of 1 and 16, and degree 84. The verifier reports `PASS: EV-ST-016 reversal identities match reversal.json`.

The model-specific spectral enclosures, nonlinear shooting hypotheses and their verification are outside this excerpt. A missed mode, vanishing divisor, loss of the orbital bound or a degenerate detector would block the respective inference. No independent validation, physical clock calibration or gravitational effect is established.
