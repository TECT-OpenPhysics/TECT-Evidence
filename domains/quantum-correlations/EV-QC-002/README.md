# EV-QC-002 · Independent choices and the opposite center

16 December 2026 · E1 · Finite Fourier example

Does changing a mode that vanishes at the opposite center leave that center unchanged after a projected cubic product? The center is unchanged in the input and the unprojected product. The finite projection produces a nonzero cross term. This is a calculation on different preparations. A passive change of which number one reads from a fixed field cannot alter that field.

## Four inputs

Use an angle $z$ on a periodic circle, normalized integration $dz/(2\pi)$ and the orthogonal projection $P$ onto labels $-6$ through $6$. Set

$$
u(z)=e^{3iz}(1+e^{iz})^3,\qquad v(z)=u(\pi-z),\qquad w=cu+dv,
\quad c,d\in\{1,i\}.
$$

The two labels are freely specified. The mode supports are disjoint, so phase rotations on their spans commute. At the centers $0,\pi$ the values of $w$ are $8c,8d$. The profiles extend over the circle. A nonzero finite Fourier difference cannot vanish on an open arc since multiplying it by a power of $e^{iz}$ gives a polynomial with only finitely many roots.

For $W=w/\sqrt{20}$ the mean square is two. In $|w|^2$ the self terms have coefficients 40 at zero and 12 at each of $\pm 2$. The positive cross band has coefficients $c\bar d(-1,3,-3,1)$ at $6,8,10,12$ and the negative band is its conjugate reflection. Thus the mean fourth power of $W$ is

$$
\frac{40^2+2\cdot12^2+2(1+9+9+1)}{20^2}=\frac{241}{50}.
$$

## The cross term

Before projection the two cubic values are $512c$ and $512d$. The terms $u^2\bar v$ and $v^2\bar u$ lie outside the mask. The coefficient of $c$ in the retained cubic comes from $u(|u|^2+2|v|^2)$. Its uncut coefficients starting at zero are

    -1   15   36   68   138   138   68   36   15   -1

Sum the first seven entries with constant and alternating signs. Reflection exchanges the roles of the two inputs. This gives

$$
P(|w|^2 w)(0)=462c+20d,\qquad P(|w|^2 w)(\pi)=20c+462d.
$$

Switching $c$ from 1 to $i$ keeps the opposite input fixed but changes its projected cubic by $20(i-1)$. In the unit-profile convention $W$, divide the cubic by $20\sqrt{20}$ and then by the single-profile peak $8/\sqrt{20}$. The resulting opposite coefficient is $1/8$. This coefficient alone gives no time law.

## Reproduction and limits

Run from the repository root with Python and its standard library.

    python -B checks/choices.py
    python -B checks/verify.py

[Source](../../../checks/choices.py) · [Expected output](../../../checks/choices.json) · [Evidence map](../../RESEARCH-MAP.md) · [Previous correlation test](../EV-QC-001/README.md)

Each row lists real and imaginary parts at zero followed by those at pi. The order is $(1,1),(1,i),(i,1),(i,i)$. The first and third rows end in $(482,0)$ and $(462,20)$. A changed fourth moment, a nonzero unprojected cross term or a different projected row would refute this calculation under the stated conventions.

This excerpt checks finite algebra only. It supplies no autonomous switch, physical apparatus, complete evolution, probability law, Bell violation or experimental evidence. Cite the file at the tested commit as described in the [repository guide](../../../README.md).
