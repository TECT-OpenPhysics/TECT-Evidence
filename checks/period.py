"""EV-ST-011. Exact rational bounds for a local clock period in a specified coefficient box."""
from fractions import Fraction as F
from math import isqrt
import json


def require(ok, name):
    if not ok:
        raise ValueError(name)


class Box:
    """Closed interval. All endpoint operations are rational except enclosed square roots."""
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        require(self.lo <= self.hi, "interval order")

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, y):
        y = lift(y)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-lift(y))

    def __rsub__(self, y):
        return lift(y) - self

    def __mul__(self, y):
        y = lift(y)
        p = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Box(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = lift(y)
        require(y.lo > 0 or y.hi < 0, "division by interval containing zero")
        return self * Box(1/y.hi, 1/y.lo)

    def __rtruediv__(self, y):
        return lift(y) / self

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "power")
        z = Box(1)
        for _ in range(n):
            z = z*self
        return z

    def sqrt(self):
        require(self.lo >= 0, "negative square root")
        d = 10**38
        return Box(F(isqrt(self.lo*d*d//1), d), F(isqrt(self.hi*d*d//1)+1, d))

    def bound(self):
        return max(abs(self.lo), abs(self.hi))

    def encloses(self, x):
        return self.lo <= lift(x).lo and self.hi >= lift(x).hi

    def show(self, places=12):
        d = 10**places
        def fmt(n):
            return ("-" if n < 0 else "") + str(abs(n)//d) + "." + str(abs(n)%d).zfill(places)
        return [fmt(self.lo*d//1), fmt(-(-self.hi*d//1))]


def lift(z):
    return z if isinstance(z, Box) else Box(z)


def pi_bound():
    # Machin's formula with alternating-series brackets.
    def atan(n):
        t = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(32))
        return Box(t, t+F(1, 65*n**65))
    return 16*atan(5)-4*atan(239)


# Hypotheses on D(x) and C(x) in F(x,h) = -x^2 C(x) + 2h D(x) - h^2.
D_BOX = [Box(".00030", ".00034"), Box(".233", ".235"), Box(".460", ".462"), Box("-2.2", "2.2")]
C_BOX = [Box(".057", ".059"), Box(".197", ".202"), Box("-.81", "-.79"),
         Box(-2, 2), Box(-5, 5)]
HMAX = F(1, 10**6)
RADIUS = F(1, 20)
ANALYTIC = F(1, 500)
CAP = 23


def twist(d, c):
    return d[2] - 3*(d[1]*c[1]+d[0]*c[2])/(2*c[0]) + 15*d[0]*c[1]**2/(8*c[0]**2)


def prove():
    pi = pi_bound()
    c, d = C_BOX, D_BOX
    R, H, h = RADIUS, ANALYTIC, HMAX
    c_floor = c[0].lo-sum(t.bound()*R**j for j, t in enumerate(c[1:], 1))
    d_cap = sum(t.bound()*R**j for j, t in enumerate(d))
    lower = R*R*c_floor-H*(2*d_cap+H)
    require(c_floor > F(".044") and d_cap < F(".014") and lower > F(".00005"), "contour")
    require((pi.hi*R)**2 < CAP**2*lower, "period bound")
    r = F(".0006")
    real_d_cap = sum(t.bound()*r**j for j, t in enumerate(d))
    margin = r*r*c_floor-h*(2*real_d_cap+h)
    require(real_d_cap < F('.000482') and margin > 0 and 2*d[0].lo > h, "turning points")
    q = h/H
    err = CAP*q*q/(1-q)
    derr = CAP/H*(2*q-q*q)/(1-q)**2
    L = twist(d, c)
    T0 = pi/c[0].sqrt()
    T1 = T0*L/c[0]
    deriv = T1+Box(-derr, derr)
    whole = T0 + T1*Box(0,h) + Box(-err,err)
    require(L.lo > F("-.85") and L.hi < F("-.65"), "twist")
    require(derr < 12 and err < F(".000006"), "tails")
    require(deriv.hi < -120 and deriv.lo > -220, "monotone period")
    require(whole.lo > 12 and whole.hi < 14, "period range")
    return dict(coefficient_box=True, h_max=str(h), radius=str(R), analytic_radius=str(H),
                complex_F_margin=str(lower), real_endpoint_margin=str(margin),
                L=L.show(), T_limit=T0.show(), linear_term=T1.show(),
                T_on_band=whole.show(), derivative_on_band=deriv.show(),
                first_order_tail_upper=Box(err).show()[1], derivative_tail_upper=Box(derr).show()[1])


if __name__ == "__main__":
    print(json.dumps(prove(), indent=2, sort_keys=True))
