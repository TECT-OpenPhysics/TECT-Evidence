# EV-ST-018 · A resonant return without accumulated displacement

**E1 · Conditional proof · 15 December 2026.** A resonance can separate a trajectory from its spatial reflection and still allow exact cancellation of the translation velocity. The mechanism here is time reversal. The earlier [invariant graph argument](../EV-ST-017/README.md) relied on a nonresonant frequency inequality.

## Assumptions

Use a reduced Hamiltonian system on a fixed charge and zero axial momentum level. Take positive actions $J$ and angles $\theta$ modulo $2\pi$. Assume the following.

- The involution $C(J,\theta)=(J,-\theta)$ reverses time. Spatial reflection $R$ commutes with the flow and adds $\pi s$ to the angles for an integer vector $s$.
- The continuous translation lift satisfies $\dot\alpha=b(J,\theta)$ with $b(Cv)=-b(v)$ for the shape $v=(J,\theta)$. The measured lift is $\ell=\alpha+L(v)$ with $L$ single-valued along the orbit.
- A trajectory starts at angle zero and reaches $\theta(T)=\pi k$ in the lift, for an integer vector $k$ and $T>0$. There is an integer vector $l$ with $l\cdot k=0$ and $l\cdot s$ odd.

The last condition concerns a true endpoint of the nonlinear flow. Rounding an approximate frequency vector alone does not supply this endpoint.

## Why the trajectory comes back

At both endpoints the reduced state is fixed by $C$. Uniqueness and time reversal give

$$J(T+t)=J(T-t),\qquad \theta(T+t)=2\pi k-\theta(T-t).$$

The shape repeats after $2T$ and its angle winding is $k$. Its actual mean angle frequency is $\nu=\pi k/T$, so $l\cdot\nu=0$. Since $b$ is odd under $C$, the two half-period integrals are opposite. The continuously lifted translation and measured position both return exactly. An overall internal phase may still advance.

The reflected orbit is different. Otherwise reflection would act on this orbit as a time shift. The function $l\cdot\theta$ has a periodic real lift by the winding relation. Under the shift this lift would change by a constant odd multiple of $\pi$ by continuity. Its integrated change over a period must be zero, a contradiction. The same reasoning permits additional identifications preserving the character $\exp(i l\cdot\theta)$.

## Uniform remainder

Suppose $T=M/r^2$ with fixed $M$ and small amplitude $r$. Assume single-valued corrections $C_d=O(r^d)$ for degrees two through six, with

$$\frac{d}{dt}\left(\alpha-\sum_{d=2}^6 C_d\right)=O(r^7).$$

Reduce any time interval modulo $2T$ using the exact return of the lift. Its remaining length is at most $2M/r^2$. Integration followed by restoring $C_5,C_6$ gives

$$\left|\Delta\left(\alpha-C_2-C_3-C_4\right)\right|\le C_M r^5.$$

In particular the translation excursion is at most of order $r^2$. This argument assumes the stated correction estimate.

## Arithmetic example and counterexample

For the last thirteen components take seven entries of $l$ equal to 6 and six equal to $-7$. Their absolute sum is 84. The target relation asks for equal block means. Shift both blocks by the same amount to the nearest integral mean, floor the entries and round up the largest remainders until both sums are correct. The maximum change is at most $3/2$. In the supplied example ordinary rounding gives signed trace $-3$ and the sum-preserving choice gives zero.

An abstract constant rotation illustrates the limit of the argument. If $l\cdot\nu=0$ and $l\cdot\theta(0)=\pi/2$, the odd observable $\sin(l\cdot\theta)$ has mean one. Resonance and an odd function alone cannot enforce cancellation. This example supplies no value for the physical reconstruction velocity.

## Reproduce the controls

From the public checkout with Python 3.12 and SymPy 1.14, run

~~~sh
python -B checks/resonance.py
python -B checks/verify.py
~~~

Compare with the [expected output](../../../checks/resonance.json) and the EV-ST-018 match line. The [source](../../../checks/resonance.py) tests the rounding, reflection sign, rejection of an off-plane input, a two-mode primitive and the abstract counterexample. See also the [earlier motion and return argument](../EV-ST-016/README.md) and [version citation guide](../../../CITATION.md).

The model-specific action matrix, return construction, frequency enclosures and motion coefficient are outside this excerpt. The public proof assumes the endpoint and correction bounds. It does not establish drift or pinning for all resonant states, an experimental result or an identification of physical time.
