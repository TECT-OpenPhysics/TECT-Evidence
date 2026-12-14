# Two noncommuting loops from four samples

**EV-ST-001 · Mathematical construction · E1**

Take a nonzero complex three-vector at each of four vertices. Its ray determines a two-plane, the orthogonal complement. We compare those planes without choosing a physical link field.

## Links

Let $F_x$ be any orthonormal two-frame in the plane at $x$. A link from $y$ to $x$ is defined if $M_{xy}=F_x^\dagger F_y$ is invertible. Use its unitary polar factor

$$
U_{xy}=M_{xy}(M_{xy}^\dagger M_{xy})^{-1/2}.
$$

For unit normals $n_x,n_y$, the eigenvalues of $M_{xy}^\dagger M_{xy}$ are $1$ and $|n_x^\dagger n_y|^2$. Indeed this matrix equals the identity minus the rank-one matrix $F_y^\dagger n_x n_x^\dagger F_y$. Orthogonal rays therefore lie outside this rule.

Under $F_x\mapsto F_xg_x$ for unitary $g_x$, functional calculus gives $U_{xy}\mapsto g_x^\dagger U_{xy}g_y$. The products

$$
X=U_{OA}U_{AB}U_{BO},\qquad Y=U_{OA}U_{AC}U_{CO}
$$

both transform by conjugation at $O$. In contrast, full square unitary frames would give products of frame changes that telescope to identity. The projection onto complementary planes matters.

## Exact example

Use coordinates in which the ray has representative $(z,1)^T$ and take the frame

$$
F(z)=\begin{pmatrix}I_2\\-z^\dagger\end{pmatrix}(I_2+zz^\dagger)^{-1/2}.
$$

The four two-component columns at $O,A,B,C$ are $0,d e_1,d e_2,i d e_2$ respectively. The links incident to $O$ are identity because those overlaps are positive definite. For the other two the overlaps, in order, are

$$
M_{AB}=\begin{pmatrix}h&b\\0&h\end{pmatrix},
\qquad M_{AC}=\begin{pmatrix}h&-ib\\0&h\end{pmatrix},
\qquad h=(1+d^2)^{-1/2},\quad b=d^2/(1+d^2).
$$

For either overlap $M$, the polar unitary is $(M+\det(M)(M^\dagger)^{-1})/\sqrt{4h^2+b^2}$. Multiplication verifies unitarity and positivity of its adjoint times $M$. Consequently

$$
X=\begin{pmatrix}a&c\\-c&a\end{pmatrix},\quad
Y=\begin{pmatrix}a&-ic\\-ic&a\end{pmatrix},\quad
a=\frac{2\sqrt{1+d^2}}{2+d^2},\qquad c=\frac{d^2}{2+d^2}.
$$

The invariant scalar is

$$
D=\frac14\Vert XY-YX\Vert_F^2
=1-\frac12\operatorname{Re}\operatorname{tr}(XYX^\dagger Y^\dagger)
=2c^4.
$$

At $d=\sqrt3$, the group commutator has half-trace $463/625$ and $D=162/625$. Scalar phases multiplying either loop cancel. The result concerns a finite readout and supplies no dynamics for an independent gauge field.

[Exact calculation](../../../checks/check.py) · [Equal-energy construction](../EV-ST-009/README.md) · [Research map](../../RESEARCH-MAP.md)
