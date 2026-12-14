# Equal energy and opposite transfer

**EV-ST-008 and EV-ST-009 · Conditional mathematics · E1**

The following result isolates what can be verified from a two-component exchange law without specifying the order-field energy. It separates the sign of transfer from an additional condition on a loop velocity.

## Setting

Use a side-16 torus of volume $V$ with $\theta=2\pi x/16$, $q=(1,1,1)$, $\alpha=e^{iq\cdot\theta}$ and spatial average $\langle\cdot\rangle$. Let the complex order field $\Psi$ have three components and let $\chi$ be scalar. Keep rectangular Fourier cutoffs $K,2K$ with finite $K\ge2$. Use exact orthogonal projections and real gradients with the ordinary volume integral. Set $S=\Psi^T\Psi$ and take a differentiable, global-phase-invariant order energy $F$. For positive $\epsilon$ use

$$
H=F[\Psi]+\int\left(\frac{|\chi|^2}{2}+\frac{|\chi|^4}{4}-\epsilon\operatorname{Re}(\bar\chi S)\right),
\qquad Q=\tfrac12\int|\Psi|^2+2Q_\chi,\quad Q_\chi=\tfrac12\int|\chi|^2 .
$$

The canonical equations are $i\dot\Psi=P_K(\nabla_{\mathbb R}F-2\epsilon\chi\bar\Psi)$ and $i\dot\chi=P_{2K}((1+|\chi|^2)\chi-\epsilon S)$. They conserve $H$ and the charge of the weighted global phase symmetry. Testing the second equation against the admitted $\chi$ removes the projection in that integral and gives $\dot Q_\chi=-\epsilon\operatorname{Im}\int\bar\chi S$.

## Matching the preparations

Let $v$ be a real unit vector and $E$ a real orthonormal frame for its complement. Put $S_j=\sin\theta_j$ and fix $w,t>0$. For $0<d<1$ choose

$$
u=(iS_1,\ iS_2-S_3+4S_2 S_3)^T,\quad
f=\sin(2q\cdot\theta),\quad
h=\sqrt{\frac{t}{1+11d^2/2}},\quad r=\sqrt{1+d^2/2},
$$

$$
\Psi=h(\alpha v+dEu),\qquad \chi_\pm=\frac{w}{r}\alpha^2(1\pm df).
$$

The reservoir modes are $0,2q,4q$ with identical powers for the two signs. Its density shifts four spatial units in the first coordinate while the order field stays fixed. The sine vanishes on the vertices $O=0$, $A=(4,0,0)$, $B=(0,4,0)$, $C=(0,0,4)$. Both fields agree at each of them. In the basis $(E,v)$ the rays are precisely those in the [loop calculation](../EV-ST-001/README.md).

The Hermitian norm has mean $\langle |u|^2\rangle=11/2$. The bilinear square $L=u^Tu$ has mean $7/2$ and zero coefficients at $2q$ and $4q$ because each summand misses at least one coordinate. Thus

$$
\langle\bar\chi_\pm S\rangle=\frac{wh^2}{r}\left(1\mp\frac{7i}{4}d^3\right).
$$

The population and quartic terms agree since the second and fourth moments of $1\pm df$ are $r^2$ and $1+3d^2+3d^4/8$. The real part of the pairing also agrees. Hence both preparations have the same full energy, the same $Q=V(t/2+w^2)$ and the same initial $(D,Q_\chi)$. The imaginary parts give

$$
\dot Q_{\chi,\pm}(0)=\pm Bp(d)d^3,\qquad
B=\tfrac74\epsilon Vwt,\quad p(d)=1/((1+11d^2/2)r).
$$

The cosine at the same frequency provides a control. Its mixed moment is real, so the transfer vanishes and the interaction energies no longer agree.

## A directional test with an explicit hypothesis

Use columns in minus, plus order. The velocities of $D$ at the common order field have form $\dot D_\pm=U+(J\pm dT)/r$. Here $U,J,T$ are its real differential on the projected contributions from $F$, the constant carrier and its modulation, respectively. They may all depend on $d,K$. Therefore

$$
W=\det(\dot Z_-,\dot Z_+)=2Bp(d)d^3(U+J/r),\qquad Z=(D,Q_\chi)^T.
$$

The modulation term cancels even when the Fourier mask truncates it. The formula is independent of the chosen frames. For $K\ge5$ the full modulated product fits the mask and vanishes at every vertex, so even the two initial loop velocities agree.

**Conditional consequence.** If the order law gives $U+J=A d^8+O(d^9)$ with $A\ne0$ and $J=O(d^8)$, then $W=2ABd^{11}+O(d^{12})$. This follows since $p=1+O(d^2)$ and $1/r=1+O(d^2)$. A common differentiable change of rate through the same initial output would force $W=0$ by the chain rule. If the excess energy along this family is $a d^2+O(d^3)$ with $a>0$, substitution gives a leading power $11/2$ of that excess.

The equal-energy identity and opposite transfer hold without the slope hypothesis. The nonzero loop slope depends on the order law. This public calculation does not establish that slope for arbitrary $F$, identify an experimental clock or distinguish this model from every alternative.

[Exact calculation](../../../checks/check.py) · [Expected output](../../../checks/expected.json) · [Research map](../../RESEARCH-MAP.md)
