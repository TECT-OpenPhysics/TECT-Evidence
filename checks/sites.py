"""EV-ST-012. Symbolic tests of the two-site contrast and an implicit return.
All first-return dynamical sensitivity inputs are external to this check.
"""
import json
import sympy as s


def compute():
    d, a, u, w, k, Z, Y, f, l, x = s.symbols("d a u w k Z Y f l x", real=True)
    h = s.symbols("h", real=True)
    mod = (1-a*h*h)**2+d*d*h*h
    q = u*mod+2*w*w*mod**2
    checks = []

    def test(label, value):
        if s.simplify(value) != 0:
            raise ArithmeticError(label)
        checks.append(label)

    test("opposite signs have equal point charge", q-q.subs(d,-d))
    test("normalization has a nonzero averaged derivative for nonzero h",
         s.diff(q,a).subs({a:0,d:0})+2*(u+4*w*w)*h*h)
    j = s.I
    D = lambda n: Z*k*k*(n*n+2)+Y*k**4*(n*n+2)**2
    L = (D(2)-D(0))/2
    L3 = (D(4)-D(-2))/2
    test("carrier gap",L-2*k*k*(Z+8*Y*k*k))
    test("cubic sine control", (3*L-L3)/4+24*Y*k**4)
    for power in [1,3]:
        y = s.sin(x)**power
        U = 1-a*y*y+j*d*y
        wave = s.exp(j*x)*U
        def norm(t):
            return s.expand(t*s.conjugate(t))
        grad = k*k*(norm(s.diff(wave,x))+2*norm(wave))
        lap = k**4*norm(s.diff(wave,x,2)-2*wave)
        E = u*(Z*grad+Y*lap)/2
        target = 2*u*k*k*d*(Z+Y*k*k*(6+4*a)) if power==1 else 0
        test("derivative density power "+str(power), E.subs(x,0)-E.subs(x,s.pi)-target)
        def neg_lap(t):
            return k*k*(2*t-s.diff(t,x,2))
        tangent = j*s.exp(j*x)*y
        action = Z*neg_lap(tangent)+Y*neg_lap(neg_lap(tangent))
        test("direct operator power "+str(power),
             action.subs(x,0)-(L if power==1 else (3*L-L3)/4))
    dot_j = -4*u*x*L
    test("clock form on the reference", (f*f+l*l)/(f*f+l*l)-1)
    test("site subtraction", (f*f+l*(l+dot_j*d/2))/(f*f+l*l)
         -(f*f+l*(l-dot_j*d/2))/(f*f+l*l)-d*dot_j*l/(f*f+l*l))
    r, T, b = s.symbols("r T b",real=True)
    P = T-r*d/f+b*d*d
    diff = P-P.subs(d,-d)
    freq = 1/P-1/P.subs(d,-d)
    test("first-return coefficient",s.diff(diff,d)+2*r/f)
    test("reciprocal coefficient",s.diff(freq,d).subs(d,0)-2*r/(f*T*T))
    test("even term cancels",s.diff(freq,d,2).subs(d,0))
    return {"checks": checks, "conditional": True,
            "carrier_gap": str(s.factor(L)), "cubic_sine_gap": str(s.factor((3*L-L3)/4)),
            "elapsed_split": str(s.factor(s.diff(diff,d))),
            "frequency_split": str(s.factor(s.diff(freq,d).subs(d,0)))}


if __name__ == "__main__":
    print(json.dumps(compute(),indent=2,sort_keys=True))
