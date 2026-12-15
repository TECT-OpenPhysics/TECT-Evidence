# EV-ST-017 · Bounded displacement on a symmetric invariant graph

**E1 · Conditional proof · 15 December 2026.** A profile can change its measured position many times and still stay close to where it started. Here is a sufficient condition for bounded displacement at exactly zero axial momentum. It deals with the entire residual in the [fourth-order estimate](../EV-ST-016/README.md).

## Statement

Work in the original time variable. Let $r$ be a small amplitude. Assume the shape after fixing charge and zero axial momentum lies on a Lagrangian graph in action-angle coordinates. Make the following assumptions explicit.

1. The flow on this graph is analytically conjugate to $\dot\vartheta=\xi$ on a torus of dimension 45. For all nonzero integer vectors $k$,

   $|k\cdot\xi|\ge r^{17/8}|k|_1^{-46}.$$
2. Spatial reflection acts by a constant shift of the base angles, leaving the actions unchanged. It commutes with the flow.
3. For the continuous lift of the translation angle $\alpha$, there is a single-valued shape correction $C$ of size $O(r^2)$ such that

   $g=\dot\alpha-\frac{dC}{dt}$

   is a function of shape, odd under reflection. On a fixed complex angle strip in the conjugate coordinates its analytic norm is $O(r^5)$. The measured position $\ell$ differs from $\alpha$ by a bounded function of size $O(r)$.

Then over **any** time span, with $\Delta$ denoting final minus initial value,

$$|\Delta\alpha-\Delta C|\le C_1r^{23/8},\qquad
|\Delta\alpha|\le C_2r^2,\qquad
|\Delta\ell|\le C_3r.$$

Both mean velocities tend to zero as the time span grows. There is no assumption of reflection symmetry at the initial point.

## Proof

A Lagrangian graph is the graph of a closed one-form. Translating the base angles preserves its cohomology class. Hence the difference between the original and reflected forms is the derivative of a periodic function. At a maximum that derivative vanishes, so the graphs meet. The intersection contains the orbit of the meeting point. The arithmetic condition makes every orbit dense on its graph. Reflection commutes with the flow, so both graphs are this same orbit closure.

In the conjugate angles reflection commutes with a dense set of translations. By continuity it is itself a translation. It preserves uniform measure. Oddness of $g$ therefore forces its mean to vanish on this individual torus. A cancellation between different trajectories on distinct tori would be insufficient.

Write $g$ in Fourier modes with coefficients $g_k$. Set $F_0=0$ and $F_k=g_k/(i k\cdot\xi)$ otherwise. On a narrower strip, analyticity gives exponential Fourier decay with some fixed $s>0$. Thus

$$\|F\|_\infty\le C_4r^{5-17/8}
\sum_{k\ne0}|k|_1^{46} e^{-s|k|_1}.$$

The sum converges, as does the differentiated series. We have $dF/dt=g$ along the exact flow. Hence $\Delta\alpha=\Delta C+\Delta F$, which gives all three bounds. This also excludes sublinear accumulation of the lifted angle.

## What the check tests

The [symbolic calculation](../../../checks/torus.py) checks the sign of cubic elimination for a scalar oscillator with frequency $\omega$ and nonlinear terms $aX^3+bX^4$. The fourth-order action Hessian is $3b-15a^2/(2\omega)$. It checks an odd translation and a primitive for a two-angle example. It also verifies the powers for a perturbation of size $O(r^3)$ with action radius $r^{1/2}$ and divisor threshold $r^{17/8}$. The smallness ratio is of order $r^{3/8}$ on a fixed strip.

Run from the public checkout using Python 3.12 and SymPy 1.14.

~~~sh
python -B checks/torus.py
python -B checks/verify.py
~~~

Expect the [stored output](../../../checks/torus.json), including true flags for odd shift and zero mean, primitive exponent 23/8 and the EV-ST-017 match line in the verifier.

## Sources and limits

This edition extends the [earlier conditional bound](../EV-ST-016/README.md). For the analytic invariant-torus theorem behind the choice of scales see [A. Bounemoura, arXiv:2006.04453v1, Theorem A](https://arxiv.org/pdf/2006.04453v1#page=2). Cite the [edition and commit](../../../CITATION.md).

The public argument assumes the graph, its frequency condition and the residual estimate. The model-specific spectrum, action Hessian, graph existence and measure estimates are outside this excerpt. The symbolic calculation cannot establish these hypotheses. A resonant trajectory requires a separate analysis. This gives no general pinning claim, physical calibration or independent experimental confirmation.
