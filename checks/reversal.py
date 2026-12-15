"""EV-ST-016. Conditional identities for zero axial momentum."""
import json
import sympy as s


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def check():
    t, a, b, c, sigma = s.symbols("t a b c sigma", real=True, nonzero=True)
    delta = b-a
    half = s.pi/delta
    speed = -c*s.cos(delta*t)/sigma
    position = -c*s.sin(delta*t)/(sigma*delta)
    require(s.simplify(position.diff(t)-speed) == 0, "derivative")
    require(s.simplify(speed.subs(t,t+half)+speed) == 0, "reversal")
    require(s.simplify(position.subs(t,t+2*half)-position) == 0, "return")
    require(s.Matrix([[1,-a],[1,-b]]).det() == -delta, "phase Jacobian")
    require(s.Matrix([[1,1],[a,b]]).det() == delta, "conserved radial rows")

    # An allowed monomial with a nonzero signed divisor has a primitive.
    w, v = s.symbols("w v", real=True)
    z = s.exp(-s.I*w*t)*s.exp(s.I*v*t)
    require(s.simplify((z/(-s.I*(w-v))).diff(t)-z) == 0, "primitive")

    # Laurent variable u=exp(i*x), angular derivative i*u*d/du.
    u = s.Symbol("u")
    co = lambda k: (u**k+u**(-k))/2
    si = lambda k: (u**k-u**(-k))/(2*s.I)
    der = lambda p: s.I*u*p.diff(u)
    avg = lambda p: s.expand(p).coeff(u,0)
    area = lambda f,g: f*der(g)-g*der(f)
    d = area(co(1),co(3))
    moment = avg(d**2*co(2))
    require(moment == 1, "reference harmonic")
    # Independent normalized wedge pairings in order AJ, AK, BJ, BK.
    angle, point = [], []
    for k in (1,3):
        for j in (1,3):
            change = 2*d*area(co(k),si(j))
            angle.append(avg(change*si(2))/(2*moment))
            point.append(s.simplify(s.expand(change).subs(u,(1+s.I)/s.sqrt(2))))
    require(angle == [-1,0,-1,-3], "harmonic response")
    require(point == [-4,4,-4,-12], "site response")
    shift = s.Matrix([0,3,-1,0])
    require(s.Matrix(angle).dot(shift) == 1 and s.Matrix(point).dot(shift) == 16,
            "translated reference")

    # Equal Toeplitz diagonals give an exact high-degree trace relation.
    even_count, odd_count = 7,6
    require(6*even_count-7*odd_count == 0, "character and trace")
    require((7*odd_count)%2 == 0 and (6*3+7*3)%2 == 1, "parities")
    return dict(half_turn_reverses_speed=True, full_turn_displacement=0,
                harmonic_weights=list(map(int,angle)), site_weights=list(map(int,point)),
                translation_control=[1,16], trace_degree=6*even_count+7*odd_count,
                scope="Conditional identities only. No spectral certificate or drift inference.")


if __name__ == "__main__":
    print(json.dumps(check(),indent=2,sort_keys=True))
