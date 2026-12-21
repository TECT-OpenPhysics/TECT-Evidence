"""EV-MA-003. Conditional response arithmetic and exact three-harmonic identity."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

# Rounded interval inputs. No solver or stationarity inference here.
SIGMA = [
    [
        "-6.13149825073068",
        "-6.13149825073067"
    ],
    [
        "-6.13149826262583",
        "-6.13149826262582"
    ],
    [
        "-6.144935066211741",
        "-6.144935066211740"
    ]
]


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


def identity():
    # Coefficients of (F wedge F') / i at signed frequencies in each wedge channel.
    # Use the complex Laurent basis, including both signs of each cosine.
    series = {}
    for key,(m,n) in zip("uwt",[(1,3),(1,5),(3,5)]):
        row = Counter()
        for a,b in product([-m,m],[-n,n]):
            row[a+b] += F(b-a,4)
        series[key] = row
    terms = Counter()
    for x,y in product(series,repeat=2):
        k = "".join(sorted((x,y)))
        for j,t in series[x].items():
            terms[k] -= t*series[y][2-j]
    expected = {"uu":1,"uw":4,"tu":2,"tw":7,"ww":3,"tt":0}
    check(dict(terms)==expected)
    # Planar controls A=(1,0), B=(0,1), C=(a,b).
    controls = []
    for a,b in [(0,0),(F(1,2),0),(1,1)]:
        z = dict(u=1,w=b,t=-a)
        controls.append(sum(v*z[x]*z[y] for (x,y),v in terms.items()))
    check(controls==[1,0,-1])
    return {k:int(v) for k,v in terms.items()},list(map(int,controls))


def run():
    l,h = pi_box()
    check(3<l<h<4)
    cs = []
    for pair in SIGMA:
        a,b = map(F,pair)
        check(a<b<0)
        cs.append((1/(64*l*l*b),1/(64*h*h*a)))
    d4,d5 = [sub(y,x) for x,y in zip(cs,cs[1:])]
    check(d4[0]>0 and d5[0]>10**6*d4[1])
    ratio = d5[0]/d4[1],d5[1]/d4[0]
    drop = d5[0]/(-cs[1][0]),d5[1]/(-cs[1][1])
    coefficients,controls = identity()
    return dict(response_inputs=SIGMA,curvatures=[dec(z,19) for z in cs],
                step_4=dec(d4,19),step_5=dec(d5,19),ratio=dec(ratio,3),
                fractional_drop=dec(drop,13),wedge_dot_coefficients=coefficients,
                planar_controls=controls,K5=inventory(5),
                scope="Conditional slope arithmetic, mode count and exact detector identity.")


if __name__=="__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
