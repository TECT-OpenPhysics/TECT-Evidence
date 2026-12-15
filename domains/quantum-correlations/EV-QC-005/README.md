# EV-QC-005 · Two different CHSH ceilings

16 December 2026 · E1 · A finite threshold control

Use one common sample for all four settings, retain every trial and use the same sign rule throughout. The local ceiling is **2**. If a response can also use the opposite setting, these three restrictions alone allow **4**. This excerpt proves the distinction with an explicit classical control. It does not verify the nonlinear evolution.

## With local responses

Write $E_{xy}$ for the raw product mean at bits $x,y$. For $S=E_{00}+E_{01}+E_{10}-E_{11}$, a common law and local conditional product kernels give

$$
|S|\le\int |a_0(b_0+b_1)+a_1(b_0-b_1)|\,d\mu\le2.
$$

Here the four conditional means lie in $[-1,1]$. For deterministic signs every integrand before absolute values is 2 or -2. Equality requires the same orientation on almost every trial. All four signs equal to one achieve 2. See [Brunner et al., equations 2–4 and 36](https://arxiv.org/abs/1303.2849v3) for the local bound and the extremal binary table.

## With a cross input

Draw a single fair sign $s$ independently of the settings. Fix $j=1$ or $-1$ before the experiment and use $u=7j/10$, $h=1/100$. Let $v_0=u+1/10$ and $v_1=u-1/10$. For each pair apply the same sign threshold at zero to the following inputs.

| Site | Local setting 0 | Local setting 1 |
| --- | --- | --- |
| A | $s h(v_y-u)$ | $s$ |
| B | $s v_1$ | $-s v_0$ |

The smallest magnitude is $h/10$. No tie occurs. A at setting zero receives a term that depends on the remote choice $y$. Direct substitution gives

$$
A_{xy}=s(-1)^{(1-x)y},\qquad B_{xy}=s j(-1)^y.
$$

The products are $j,j,j,-j$. Hence $S=4j$. This is sharp since each raw product lies in $[-1,1]$. Equality in the absolute bound requires each product to be its extreme value with the corresponding CHSH sign, up to one overall reversal, almost surely.

Each individual sign is fair under this specific mixture. Conditioning on $s$ exposes the remote dependence immediately. A classical simulator can reproduce the table by sending the bit $y$ to A. The same table cannot be reproduced under the local product condition. The setting rule explains why the local bound does not apply. No selective sample or change of detector is needed.

## Replay and limits

    python -B checks/ceilings.py
    python -B checks/verify.py

[Source](../../../checks/ceilings.py) · [Expected output](../../../checks/ceilings.json) · [Prior selection test](../EV-QC-004/README.md) · [Evidence map](../../RESEARCH-MAP.md) · [Citation guide](../../../CITATION.md)

Expect local extrema -2 and 2 over 16 assignments, margin 1/1000 in the illustrative control, and scores 4 and -4 when A receives the cross input. A failed sign, a zero margin or unequal marginal frequencies would reject this example. The control parameter is illustrative. This is no claim of an isolated Bell experiment, quantum origin, measured coupling or physical signaling.
