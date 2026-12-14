# EV-ST-015 · How a high region can move without losing contrast

**E1 · Conditional argument and symbolic checks · 14 December 2026**

A detector at a fixed site can lose its entire signal even if the profile keeps its shape. This note derives a first-order test and describes how equal charge and energy can coexist with motion. It uses the standing profile from [EV-ST-014](../EV-ST-014/README.md).

## Assumptions

Consider a smooth finite-dimensional Hamiltonian system in real coordinates with the Euclidean inner product. The matrix $J$ acts as multiplication by $-i$, so $J^T=-J$ and $J^T J=I$. Let the commuting conserved generators $P,Q$ act by angular translation $x\mapsto x-\alpha$ and a common internal phase. Assume these actions are linear and orthogonal.

In the phase frame let $E=H-\mu Q$ have a critical profile $U_*$, with $P(U_*)=0$. Set $L=E''(U_*)$, $p=\nabla P(U_*)$, $q=\nabla Q(U_*)$, $T=Jp$ and $Z=Jq$. Assume $T,Z$ are independent and orthogonal, and

$$
Lw=p,\qquad w^Tq=0,\qquad \sigma=w^Tp<0 .
$$

For the nonlinear inference assume that a conserved, symmetry-invariant smooth function has zero gradient at the profile and a strictly positive Hessian on the orthogonal complement of $T,Z$. Assume a smooth local orbit with compact closure equal to the orbit and compatible phase and translation coordinates. These are substantive hypotheses. The public calculation does not certify them for any given Hamiltonian.

## Shape and speed

Symmetry implies $LT=LZ=0$. A solution of the linearized equation from $w$ is $w+tT$. The corresponding two-coordinate evolution has a square-zero generator, so its growth is linear. This direction has negative second variation $w^TLw=\sigma$.

At a nearest orbit point the error is normal. Taylor expansion of the assumed conserved function bounds its difference from its orbit value above and below by positive multiples of squared distance in a small tube. Conservation and a first-exit argument keep solutions at distance $O(d)$ for all time when the initial distance $d$ is sufficiently small.

In a moving frame impose $(Jw)^Th=Z^Th=0$ on the deviation $h$. Pairing the test vectors against $T,Z$ gives diagonal entries $\sigma,\|Z\|^2$ and zero off the diagonal. Local coordinates exist by the implicit function theorem, with $h=O(d)$. Denote the phase parameter along $Z$ by $\phi$. Differentiating in the frame gives

$$
\dot h=JLh-\dot\alpha T-\dot\phi Z+O(d^2+d|\dot\alpha|+d|\dot\phi|).
$$

The two constraints first imply velocities $O(d)$. Now $(Jw)^TJLh=p^Th$, and $p^Th=P(U(0))+O(d^2)$ by conservation. Thus

$$
\alpha(t)-\alpha(0)=t P(U(0))/\sigma+O(d^2 |t|).
$$

Uniformity follows from the assumed orbit control and compact symmetry orbit. Exactly zero momentum cancels only the displayed first-order term.

## Matching two invariants

Assume additionally $q\ne0$ and a vector $v$ with $q^Tv=p^Tv=0$ and $\lambda=v^TLv>0$. Add $\tau(w+a v)$ to the reference and restore the original charge by a correction along $q$. It exists locally and is $O(\tau^2)$ since the leading perturbation is tangent. The change of energy equals the change of $E$ on this surface. Dividing by $\tau^2$ gives a smooth expression

$$
(\sigma+a^2\lambda)/2+O(\tau).
$$

It has a simple root in $a$ at $\tau=0$, $a=\sqrt{-\sigma/\lambda}$. Hence a nearby choice of $a$ restores the energy exactly. Momentum is $\tau\sigma+O(\tau^2)$ and the angular velocity is $\tau+O(\tau^2)$. The construction does change momentum.

## Fixed-site test

Suppose the smooth phase-independent reading divided by a positive prefactor is $f(x)=64\cos^6(x)\sin^2(x)$ on the reference. Translation gives $f(x-\alpha)$ up to $O(d)$ for the nearby solution. The difference between sites $\pi/4$ and $0$ is initially $4+O(\tau)$ and becomes $-4+O(\tau)$ near time $\pi/(4\tau)+O(1)$ for small positive $\tau$. In coordinates moving with the profile the contrast persists. A pure translation at speed $\nu$ gives a derivative with respect to speed of $16t$ at zero speed at the first site. This last derivative concerns the translated reference alone.

## Reproduce the algebra

Run the following from the root of the [same public edition](../../../CITATION.md).

    python -B checks/drift.py
    python -B checks/verify.py

The [source](../../../checks/drift.py) checks the sign of the projection in four real coordinates, the two-coordinate exponential, the quadratic cancellation and the profile swap. Expect [drift.json](../../../checks/drift.json) with a unit-prefactor difference of 4 and derivative of 16 times elapsed model time. The verifier prints `PASS: EV-ST-015 drift identities match drift.json`.

A failed normal bound, extra neutral mode, degenerate slope or uncontrolled accumulated error invalidates the respective inference. The stationary enclosure, full Hessian and model-specific coefficients are outside this excerpt. The check does not integrate an evolution equation. No laboratory clock, physical volume density, gravity or continuum claim follows.
