"""Exact checks on two reservoir modes and the initial phase rate. SymPy 1.14."""
import json
import sympy as s

I, R = s.I, s.Rational
a, b, w, t, e, L, k, z = s.symbols("a b w t e L k z", real=True)
u = s.Symbol("u", nonzero=True)


def zero(expr):
    if s.simplify(s.expand(expr)) != 0:
        raise ArithmeticError(expr)


def avg(expr):
    return s.expand(expr).coeff(u, 0)


def test():
    q = (1, 1, 1)
    reservoir = [(2, 2, j) for j in (2, 1)]
    order = [tuple(x-y for x, y in zip(m, q)) for m in reservoir]
    if max(map(max, reservoir)) > 2 or max(max(map(abs, m)) for m in order) > 1:
        raise ValueError("rectangular mask")
    slopes = []
    for sign in (-1, 1):
        # u = exp(i k z), with the plane factor removed. Use the inverse
        # monomial for conjugation. Constant terms implement exact averages.
        h = a + sign*I*b/u
        hc = a - sign*I*b*u
        n = h*hc
        zero(avg(n)-(a*a+b*b))
        zero(avg(n*n)-(a*a+b*b)**2-2*a*a*b*b)
        zero(avg(h+hc)/2-a)
        delta = (w**2*(avg(n)-1)/2+w**4*(avg(n*n)-1)/4
                 -e*w*t*(avg(h+hc)/2-1))
        zero(s.expand(delta).subs(b**4, (1-a*a)**2).subs(b*b, 1-a*a)
             - e*w*t*(1-a) - w**4*a*a*(1-a*a)/2)
        # -Im[(v^T dot(Psi))/(v^T Psi)] for an order eigenplane.
        h_z = h.subs(u, s.exp(I*k*z))
        velocity = -I*(L-2*e*w*h_z)
        rate = -s.im(velocity.expand(complex=True))
        zero(rate-(L-2*e*w*(a+sign*b*s.sin(k*z))))
        slope = s.diff(rate, z).subs(z, 0)
        zero(slope+2*sign*e*w*b*k)
        slopes.append(slope)
        zero(rate.subs({b:0, a:1})-(L-2*e*w))
        zero((n-1).subs({b:1, a:0}))
        zero(h.subs(u, -u)-a+sign*I*b/u)
    zero(sum(slopes))
    # Exact nondegenerate pair of normalized amplitudes. No fitted scale.
    A, B = R(3, 5), R(4, 5)
    zero(A*A+B*B-1)
    samples = [s.simplify(x.subs(b, B)/(e*w*k)) for x in slopes]
    if samples != [R(8, 5), -R(8, 5)]:
        raise ValueError("opposite signs")
    return {"order_modes":order, "reservoir_modes":reservoir,
            "average_fourth_moment_excess":"2*a^2*b^2",
            "sign_order":[-1, 1], "example_b":str(B),
            "slopes_in_units_e_w_k":list(map(str, samples))}


if __name__ == "__main__":
    print(json.dumps(test(), sort_keys=True, indent=2))
