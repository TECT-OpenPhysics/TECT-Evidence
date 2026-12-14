# EV-ST-014 · Can local structure stay concentrated?

**14 December 2026 · E1 · Conditional geometry and stability test**

We ask how rapidly an internal direction changes between neighboring points. The answer can vary in space even when the common phase of the field is discarded. A high value is a property of the field in the specified coordinates. No measurement of the volume of space is implied.

## An observable with a null test

For a complex vector field $\Psi$, let $\rho=\Psi^\dagger\Psi$ and $P=\Psi\Psi^\dagger/\rho$ where $\rho>0$. This uses the same line as the [loop construction](../EV-ST-001/README.md). Along each coordinate the loss of normalized overlap is

$$
1-\mathrm{tr}\big(P(x)P(x+h e_j)\big)=\tfrac12\|P(x+h e_j)-P(x)\|_F^2 .
$$

Divide by $h^2$ and sum the limits over the axes. Differentiating the quotient gives

$$
\mathcal S=\tfrac12\sum_j\mathrm{tr}[(\partial_j P)^2]
=\frac1{\rho}\sum_j\|(I-P)\partial_j\Psi\|^2 .
$$

Its units are inverse squared model length. For a regular amplitude-weighted observable put

$$
\mathcal W=\sum_j\left(\rho\|\partial_j\Psi\|^2-|\Psi^\dagger\partial_j\Psi|^2\right).
$$

This equals $\rho^2\mathcal S$ off zeros and is polynomial everywhere. The unweighted detector is undefined at zeros. A common phase gradient contributes only a multiple of $\Psi$ and drops out. This cancellation does not add a local phase symmetry to the equations. A field $f(x)v$ with fixed direction $v$ has zero variation wherever defined, including the initial profile in the [two-clock study](../EV-ST-012/README.md).

## Fixed regions under explicit assumptions

Assume the order field has the form

$$
\Psi=e^{i(\theta_2+\theta_3)}(A\cos x+B\cos 3x),\qquad
\theta=\kappa X,\quad x=\theta_1 .
$$

Here $X$ denotes the spatial coordinates and $A,B$ can depend on time. Assume $\|B\|<\|A\|/10$ and nonparallel directions. Write $c=\cos x$, $q=4c^2-3$ and $G=\|A\|^2\|B\|^2-|A^\dagger B|^2>0$. The Wronskian of the two cosines is $-8c^3\sin x$, so

$$
\mathcal W=64\kappa^2 G c^6\sin^2 x,\qquad
\mathcal S=\frac{16\kappa^2 G\sin^2(2x)}{\|A+qB\|^4}\quad(c\ne0).
$$

The weighted shape $64y^3(1-y)$ with $y=c^2$ peaks at $y=3/4$ with value $27/4$. Its angular mean is $5/2$, using the constant coefficient of each even power of cosine. Thus the **weighted peak is exactly 2.7 times the spatial mean**.

For the unweighted detector use the open slab around $\pi/4$ where $\sin^2(2x)>3/4$ and the open slab around zero where $\sin^2(2x)<1/64$. Use the connected components containing those angles. Neither approaches a node. Since $0.7\|A\|<\|A+qB\|<1.3\|A\|$, the lower bound on the first slab divided by the upper bound on the second is

$$
\frac34\,64\left(\frac7{13}\right)^4=\frac{115248}{28561}>4 .
$$

The two ratios refer to different detectors and comparisons. The regions are sheets extended along two directions. The tensor before taking the spatial trace has rank at most one in this example and cannot define a three-dimensional volume form.

## What makes a conditional all-time conclusion possible?

Suppose a Hamiltonian evolution preserves this symmetry class and a compact charge shell. Suppose every minimizer of the energy on that shell in the class satisfies the two strict assumptions on $A,B$. Then compactness supplies a uniform positive lower bound on $G$ near the minimizing set. The energy has a strictly positive gap above its minimum outside that neighborhood. A sufficiently low energy sublevel stays inside for all times by conservation. Hence the two slab bounds persist with a positive floor on the high slab. This argument does not require any one minimizing state to be isolated.

The wider study verifies those hypotheses for a finite nonlinear model and constructs a separate family of moving regions. For the moving family stability allows arbitrary small perturbations and a change of position. It cannot be combined with the fixed-position result to infer unrestricted stability at one site. A shifted pair of real tangent vectors $p_+,p_-$ gives the identity

$$
\|p_+ e^{ix}-p_- e^{-ix}\|^2=\|p_+\|^2+\|p_-\|^2-2(p_+\cdot p_-)\cos(2x).
$$

That algebraic cross term alone does not construct a nonlinear solution.

## Reproduction and limits

Use Python 3.12 with the [project dependencies](../../../requirements.txt). Run `python -B checks/texture.py` to reproduce [texture.json](../../../checks/texture.json). Run `python -B checks/verify.py` and expect `PASS: EV-ST-014 directional geometry matches texture.json`. The [standalone source](../../../checks/texture.py) checks the projector and phase identities, both profile comparisons, null controls and the opposite-shift cross term. See [citation guidance](../../../CITATION.md) for the exact edition.

The public excerpt assumes the profiles and conditions just stated. It omits the originating energy estimates, current variation, full spectral bounds and nonlinear traveling-wave proof. It supplies no identification with physical compression, a stable particle, gravity or a clock shift. Independent verification is open.
