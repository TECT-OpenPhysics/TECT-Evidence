# EV-ST-024 · Two initial readings and their subsequent dependence

**Conditional signal calculation · E1 · 15 December 2026.** Two clocks can start with independently specified amplitudes and phases yet fail to evolve independently. Here is an exact two-frequency example with no spatial motion. It separates an arrival shift on a long beat from a difference in mean clock rate.

## Two local signals

Let $z_1,z_2$ be complex inputs with $N_j=|z_j|^2$. Define angular frequencies $\nu_j=\omega+\alpha N_j+\beta N_k$ for $k\ne j$, with $\omega>0$ and $C=\beta-\alpha>0$. Use sufficiently small inputs. This example assumes the frequency law. Use the same increasing zero of the imaginary part at each output. The complex coordinates of this example represent two quadratures at each site.

$$
\binom{F_O(t)}{F_I(t)}=
H\binom{z_1 e^{i\nu_1 t}}{z_2 e^{i\nu_2 t}},\qquad
H=\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$

Since $H^{-1}=H/2$, the two complex initial outputs can be prescribed arbitrarily. The real rank is four. Write $\delta=\nu_2-\nu_1=C(N_1-N_2)$, $W=(\nu_1+\nu_2)/2$, $c=\cos(\delta t/2)$, $s=\sin(\delta t/2)$ and let $P$ swap the outputs. Conjugating the two diagonal phases gives

$$
F(t)=e^{iWt}(c\,\mathrm{Id}-i sP)F(0).
$$

The off-diagonal factor has magnitude at most $\min(1,|\delta t|/2)$. At $t=\pi/|\delta|$ for unequal powers the outputs are exchanged up to a common phase. Each modal power is conserved. A different initial pair can also change $W$ and $\delta$.

## Equal powers across two preparations

Take $r>0$, $F_O(0)=r$, $F_I^\pm(0)=r(1\pm i)/2$. Both preparations have powers $(5,1)r^2/8$ and the same initial outer value and derivative of the imaginary part. Their initial outer second derivatives differ by $\omega C r^3/2+O(r^5)$, from differentiating the two exponentials. Thus even the pair of real signal and slope is insufficient to determine its own evolution.

The outer plus signal times the conjugate of the outer minus signal, divided by $r^2$, is $c^2+i s^2/2$. Its argument is the difference of the continuous phases. It is zero at the start and reaches $\pi/2$ at $t_b=2\pi/(Cr^2)$.

Why do phase differences give valid arrival comparisons? For $a=|z_1|>b=|z_2|$, each output phase is $\nu_1 t$ plus a constant and a correction of magnitude at most $\arcsin(b/a)$. This follows by factoring out the larger term. The correction speed is at most

$$
|\delta| b/(a-b)=C b(a+b).
$$

Thus both phases increase with speed $\omega+O(r^2)$ on the prepared pair. Every upward tick is simple. Both mean rates are $\nu_1/(2\pi)$. At exact balance a combination may be silent, so no tick comparison is automatic.

Let $d_n$ be the plus arrival time minus the minus arrival time at the **outer** site. At fixed positive index $n$, evaluating the relative phase at the minus arrival gives

$$
d_n=-\frac{C^2}{32\omega}\left(\frac{2\pi n}{\omega}\right)^2 r^4+O_n(r^6).
$$

Indeed $s=\delta t/2+O((\delta t)^3)$ there and the argument starts at $s^2/2+O(s^4)$. At the tick nearest in index to $\nu_1 t_b/(2\pi)$ the arrival is within bounded time of $t_b$. The difference approaches $-\pi/(2\omega)$ with error $O(r^2)$. It remains bounded indefinitely. Both statements concern changes between preparations at one site.

## A separate rank diagnostic

When the leading row at both sites is the sum instead of opposite weights, linear rank falls to two. Suppose the output difference at zero time starts with the cubic

$$
(L|z_1|^2+M|z_2|^2)z_1+(L|z_2|^2+M|z_1|^2)z_2
$$

with real coefficients and analytic terms of order five or higher. At real inputs $x,y$, subtract the first row from the second for each quadrature. The leading real block determinant is the derivative of the cubic in direction $(-1,1)$. The imaginary block uses the difference of the two cubic weights. Their product is $(L-M)(3L-M)(x^2-y^2)^2$. For fixed unequal absolute input ratio and nonzero coefficient this restores local rank at small positive scale. The inverse loses uniform conditioning.

## Scope and replay

This excerpt proves signal identities under the stated assumptions. The full field construction, profile coefficients and controlled corrections lie outside this calculation. Local selection does not establish spatially confined operation, a speed of communication or an observed physical time effect. See also the [bound for regular spatial crossings](../EV-ST-023/README.md).

Use this page and the [symbolic calculation](../../../checks/transfer.py) at one commit, with the [pinned dependencies](../../../requirements.txt). Run

    python -B checks/transfer.py
    python -B checks/verify.py

Expect rank 4, power fractions 5/8 and 1/8, relative phase pi/2 and early timing factor -1/32 in [transfer.json](../../../checks/transfer.json). The combined verifier compares the output to the stored calculation. This is an internal replay.
