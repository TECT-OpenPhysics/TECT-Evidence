"""EV-MA-004 | Exact signed-frequency control, counts and conditional step ordering."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json

# Outward angular response intervals, K=3 through K=7.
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
        "-6.1449350662117404751",
        "-6.1449350662117404750"
    ],
    [
        "-6.1449350662122789827",
        "-6.1449350662122789826"
    ],
    [
        "-6.1450322012112676559",
        "-6.1450322012112676558"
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


def seventh():
    # Synthetic planar cosine vectors. Build the Laurent series of (F wedge F') / i.
    modes = {1:(-1,0),3:(-3,0),5:(1,0),7:(0,1)}
    row = Counter()
    for m,n in combinations(modes,2):
        a,b = modes[m]
        c,d = modes[n]
        for x,y in product([m,-m],[n,-n]):
            row[x+y] += F((a*d-b*c)*(y-x),4)
    check(all(row[j]==-row[-j] for j in list(row)))
    def coefficient(cut):
        return -sum(t*row[2-j] for j,t in list(row.items()) if max(abs(j),abs(2-j))<=cut)
    full,short = coefficient(12),coefficient(10)
    check((full,short)==(-3,0))
    return [int(full),int(short)]


def quotient(x,y):
    check(x[0]>0 and y[0]>0)
    return x[0]/y[1],x[1]/y[0]


def run():
    l,h = pi_box()
    check(3<l<h<4)
    c = {}
    for k,pair in enumerate(SIGMA,3):
        a,b = map(F,pair)
        check(a<b<0)
        c[k] = 1/(64*l*l*b),1/(64*h*h*a)
    d = {k:sub(c[k],c[k-1]) for k in range(4,8)}
    check(0<d[6][0] and d[6][1]<d[4][0] and d[4][1]<d[7][0] and d[7][1]<d[5][0])
    first,last = quotient(d[5],d[4]),quotient(d[7],d[6])
    check(last[0]>first[1])
    return dict(inputs=SIGMA,K6=inventory(6),K7=inventory(7),last_pair_control=seventh(),
                steps={str(k):dec(x,25) for k,x in d.items()},
                first_ratio=dec(first,1),last_ratio=dec(last,1),
                even_ratio=dec(quotient(d[6],d[4]),10),odd_ratio=dec(quotient(d[7],d[5]),10),
                scope="Rounded slope inputs, exact planar control and counts. No stability calculation.")


if __name__=="__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
