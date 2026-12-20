"""Exact harmonic readout and signed response checks. Python 3.12, SymPy 1.14."""
import json
import sympy as s

I = s.I
z = s.Symbol("z", nonzero=True)

def check(test, label):
    if not test:
        raise ArithmeticError(label)

def cos(n):
    return (z**n + z**(-n))/2

def sin(n):
    return (z**n - z**(-n))/(2*I)

def dx(f):
    return s.expand(I*z*s.diff(f, z))

def coeff(f, n):
    return s.expand(f).coeff(z, n)

def mask(f, k):
    return sum(coeff(f, j)*z**j for j in range(-k, k+1))

def run():
    a, b, c, d = s.symbols("a b c d", real=True)
    F, L = cos(1), cos(3)
    N = s.expand(F*dx(L)-L*dx(F))
    check(s.expand(N+2*sin(2)+sin(4)) == 0, "wedge")
    ref = coeff(N**2, 2)
    check(ref == 1, "nonzero harmonic")
    def angle(u, v):
        change = u*dx(L)+F*dx(v)-v*dx(F)-L*dx(u)
        C = coeff(2*N*change, 2)
        return s.expand(-s.im(C)/(2*ref))
    row = angle(a*sin(1)+b*sin(3), c*sin(1)+d*sin(3))
    check(s.expand(row-a-3*b+c) == 0, "detector differential")
    check(angle(-dx(F), -dx(L)) == 1, "translation sign")
    test = [2, 4, 6]
    g = s.symbols("g2 g4 g6", real=True)
    h = s.symbols("h2 h4 h6", real=True)
    G = s.Symbol("g0", real=True)+sum(x*cos(k) for x,k in zip(g,test))
    H = sum(x*sin(k) for x,k in zip(h,test))
    norm = coeff(H*H, 0)
    check(norm == sum(x**2 for x in h)/2, "sine normalization")
    r, t, q, e = s.symbols("r t q epsilon", positive=True)
    momentum = sum(k*coeff(r*G+I*t*H,k)**2 for k in range(-6,7))/2
    weight = s.expand(momentum).coeff(t).coeff(r)
    check(s.expand(momentum-r*t*sum(k*x*y/2 for k,x,y in zip(test,g,h))) == 0,
          "reservoir momentum")
    check(s.cancel((r**2*q+t**2*norm-q).subs(r**2,1-t**2*norm/q)) == 0,
          "exact charge")
    rate = angle(-2*e*t*mask(F*H,3), -2*e*t*mask(L*H,3))
    check(s.expand(rate+e*t*(5*h[0]+2*h[1])) == 0, "projected exchange")
    matched = dict(zip(h, (3*g[2], 0, -g[0])))
    sixth = dict(zip(h, (0, 0, 1)))
    check(s.expand(weight.subs(matched)) == 0 and rate.subs(matched) == -15*e*g[2]*t,
          "matched counterexample")
    check(weight.subs(sixth) == 3*g[2] and rate.subs(sixth) == 0, "sixth kick")
    # A missing projection gives a different test.
    check(angle(-2*e*t*F*H, -2*e*t*L*H) != rate, "projection control")
    V, kappa, P, sigma = s.symbols("V kappa P sigma", nonzero=True, real=True)
    energy = V*(P/(V*kappa))**2/(2*sigma)
    check(s.diff(energy,P,2) == 1/(V*kappa**2*sigma), "total energy curvature")
    return dict(reference=str(ref), angle_row=str(row), momentum_factor=str(weight),
                instantaneous_angle_rate=str(rate), matched_rate=str(rate.subs(matched)),
                sixth_rate=str(rate.subs(sixth)), sixth_momentum_factor=str(weight.subs(sixth)),
                curvature=str(s.diff(energy,P,2)), projection_control=True,
                scope="Conditional harmonic algebra. No stationary solve or physical calibration.")

if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
