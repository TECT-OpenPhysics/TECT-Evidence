# EV-MA-016 | A fourth coefficient with two subsequential limits

30 December 2026 · Conditional E1 · [Corrected angular rate](../EV-MA-015/README.md) · [Position convention](../EV-MA-013/README.md) · [Map](../../RESEARCH-MAP.md)

## Result

Let $\alpha$ be the translation angle in the original moving chart. Take the fourth Taylor coefficient at each fixed time, with $[s^4]=\partial_s^4|_0/24$. For a particular analytic family on all four levels the ordinary mean satisfies

$$
\frac{1}{T}\int_0^T [s^4]\dot\alpha\,dt =
 -2r\Delta\sin(\Omega T)+O(T^{-1}).
$$

Here $0.786874836<\Omega<0.786874837$ in inverse model time and $-0.236486461<-2r\Delta<-0.236486460$ in the specified amplitude convention. Taking $\Omega T=2\pi n+\pi/2$ and $2\pi n+3\pi/2$ gives distinct limits. The same family after subtraction of the quadratic primitive has zero limiting coefficient mean. This distinction is consistent with the finite displacement bound.

## Construction and conditional proof

Keep side 16, cutoffs 15 and 30, normalized charge $43/432$, normalized momenta $(0,43/432,43/432)$ and the original nonlinear EXCH time. Use the standing sheet and remove the transverse carriers of weights one and two. For offset $q=(20,0)$ both signs retain only reservoir rows. No higher multiples survive. Take the top eigenlines of multiplication by the squared standing reservoir compressed to even wave numbers, cosine and sine respectively. With $c=1-2\mu$ and eigenvalue $\lambda$, the positive frequency is $\sqrt{(c+\lambda)(c+3\lambda)}$. In each doubled column normalize the squared norm of the first side minus that of the second to one, with first cosine or sine entry positive.

Use a positive cosine line at $q$ with frequency $a$ and a positive sine line at $-q$ with frequency $b$, together with their real partners. Denote the paired axial functions by $(x,y),(u,v)$. Their four offsets in this order are $q,-q,-q,q$ with signed frequencies $a,-a,b,-b$. Equal signed norms and opposite parity balance the transverse levels. Put $\Omega=a+b$.

Write $G$ for the standing reservoir. After a phase correction $ds^2$ the second order response consists of a real static cosine column $L$ and sine columns $W_\pm$ at $\pm\Omega$. The static source in the reservoir gradient is $2G(x^2+xy+y^2+u^2+uv+v^2)$. The mixed sources are $2G(xu+xv+yu)$ and $2G(yv+yu+xv)$. Solve the full axial linear equations with the static charge constraint. Project the mixed response onto the translation row to obtain $[s^2]\alpha=2r\cos(\Omega t)$.

At zero time the initial field is $\ell U_*+s v_1(0)+s^2 J_2$, where $J_2=L+W_++W_-$ and $v_1$ is the four-term first variation. Use the root near one of

$$
 \bar Q_* (\ell^2-1)+(1-\ell)s^2 M+s^4\bar Q(J_2)=0,
 \qquad M=\langle x^2+y^2+u^2+v^2\rangle .
$$

This enforces charge exactly with $\ell=1+O(s^4)$. Each axial function in a transverse column is initially real, so the axial momentum is zero. The correction has zero transverse offset.

The third coefficient has secular multipliers $-it\delta_E$ and $-it\delta_O$ on the two positive lines and conjugates on their partners. They come from projection of the cubic source including the static, mixed and phase responses. The extra forcing frequencies in the $q$ column are $2a+b$ and $-a-2b$, beyond both maxima in magnitude. Simplicity and separation from the opposite sector are inputs to this excerpt. All remaining third terms are bounded exponentials. The order-two alignment contributes only bounded products to them.

A pair at opposite offsets has labels (zero, even) or ($\pm\Omega$, odd) under reflection. The second response has the same labels. Every frequency-zero term made from two such labels is even and cannot translate. Pairing an input with the bounded third terms cannot give a constant either, by reflection and the opposite-sector separation. The quadratic rate coefficient at $+\Omega$ is $-i\Omega r$ using $e^{-i\Omega t}$. The two secular multipliers give a real rate $-2r\Omega(\delta_E+\delta_O)t\cos(\Omega t)$ plus a bounded sum of nonconstant exponentials. Integrating proves the result with $\Delta=\delta_E+\delta_O$.

## Reproduction and limits

Run `python -I -B checks/endpoint.py` and compare [expected output](../../../checks/endpoint.json). Then run `python -B checks/verify.py`. Formal multiplication checks the three second sources, four third forces and their 27-term scalar contraction. Exact arithmetic combines rounded input boxes for the shifts and angular response. This gives a wider amplitude interval than the full calculation. The profile, Hessians, spectral isolation, solves and projected intervals are inputs. Reopen on a failed level, incorrect projection or missing secular contribution.

This is a Taylor-coefficient counterexample. The oscillation provides no constant drift, fixed-amplitude long-time conclusion, density-detector limit, continuum result or physical validation.
