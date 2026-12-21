"""EV-MA-002 conditional arithmetic. Standard library only. No equilibrium solve."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

# Outward input intervals from the two stationary solves and one restricted block.
INPUT = {
    "old": [
        "-6.13149825073068",
        "-6.13149825073067"
    ],
    "new": [
        "-6.13149826262583",
        "-6.13149826262582"
    ],
    "restricted": [
        "-6.13149826358654",
        "-6.13149826358653"
    ]
}


def check(x):
    if not x:
        raise ArithmeticError("invalid conditional comparison")


def pi_box():
    # Machin identity with adjacent partial sums of the alternating series.
    def atan(q):
        a = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(20))
        return a,a+F(1,41*q**41)
    a,b = atan(5)
    c,d = atan(239)
    return 16*a-4*d,16*b-4*c


def dec(pair, digits):
    base = 10**digits
    def out(i):
        p,q = divmod(abs(i),base)
        return ("-" if i<0 else "")+str(p)+"."+str(q).zfill(digits)
    a,b = pair
    return [out((a*base)//1),out(-((-b*base)//1))]


def sub(y,x):
    return y[0]-x[1],y[1]-x[0]


def inventory(K):
    # Independently enumerate the unstripped Fourier grid, including the axial entries.
    blocks = Counter()
    total = 0
    for weight,copies in [(1,3),(2,1)]:
        span = range(-weight*K,weight*K+1)
        for x,y,z in product(span,repeat=3):
            total += 2*copies
            q = (y-weight,z-weight)
            if q==(0,0):
                continue
            idx = min(q,(-q[0],-q[1]))
            # +x counts a cosine, -x its sine. Zero contributes only a cosine.
            blocks[(idx,(x+weight-1)%2,x>=0)] += copies
    axis = total-2*sum(blocks.values())
    check(axis==2*(3*(2*K+1)+(4*K+1)))
    check(total==2*(3*(2*K+1)**3+(4*K+1)**3))
    return dict(real=total, axis_real=axis, paired_blocks=len(blocks),
                histogram=sorted(Counter(blocks.values()).items()))


def run():
    l,u = pi_box()
    check(3<l<u<4)
    curvature = {}
    for key,x in INPUT.items():
        a,b = map(F,x)
        check(a<b<0)
        curvature[key] = (1/(64*l*l*b),1/(64*u*u*a))
    d = sub(curvature["new"],curvature["old"])
    profile = sub(curvature["restricted"],curvature["old"])
    extra = sub(curvature["new"],curvature["restricted"])
    check(d[0]>0 and profile[0]>0 and extra[1]<0)
    drop = (d[0]/(-curvature["old"][0]),d[1]/(-curvature["old"][1]))
    return {"inputs":INPUT,"K3":inventory(3),"K4":inventory(4),
            "curvature_difference":dec(d,19), "relative_drop":dec(drop,15),
            "first_change":dec(profile,19),"last_change":dec(extra,19),
            "scope":"Conditional unit conversion and mode inventory only."}


if __name__=="__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
