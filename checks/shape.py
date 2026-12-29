"""EV-MA-009. Offset and parity counts, cubic division and interval controls."""
from fractions import Fraction as F
from itertools import product
import json


def check(ok):
    if not ok:
        raise ValueError("control failure")


def boxes(K):
    sides={}
    for b in (1,2):
        for y,z in product(range(-b*K,b*K+1),repeat=2):
            q=(y-b,z-b)
            if q!=(0,0):
                sides.setdefault(q,set()).add(b)
    return sides


def minus(q):
    x,y=q
    return -x,-y


def weight(q):
    x,y=q
    return (x+y if x*x+y*y<16 else 0)


def count():
    sides=boxes(15)
    offsets=set(sides)|{minus(q) for q in sides}
    key={}
    for q in offsets:
        left,right=(sides.get(r,set()) for r in (q,minus(q)))
        # Oriented signature. Reservoir-only pencils lose their offset dependence.
        key[q]=(tuple(sorted(left)),tuple(sorted(right)),tuple(sorted(q)) if 1 in left|right else ())
    active={q for q in offsets if weight(q)}
    all3=set()
    reps=set()
    live=0
    for a,b in product(active,offsets):
        c=(-a[0]-b[0],-a[1]-b[1])
        if c not in offsets or a>min(t for t in (a,b,c) if t in active):
            continue
        row=tuple(sorted((a,b,c)))
        if row in all3:
            continue
        all3.add(row)
        if weight(a)+weight(b)+weight(c)==0:
            continue
        live+=1
        pair=[tuple(sorted(key[q] for q in vec)) for vec in (row,tuple(map(minus,row)))]
        reps.add(min(pair))
    sectors=[(e,s) for e in range(2) for s in range(2)]
    allowed=[r for r in product(sectors,repeat=3)
             if sum(e for e,s in r)%2==1 and sum(s for e,s in r)%2==0]
    classes={min(key[q],key[minus(q)]) for q in offsets}
    return dict(signed_offsets=len(offsets),nonzero_weights=len(active),with_active_leg=len(all3),
                nonadditive=live,compressed=len(reps),classes=len(classes),sector_tests=len(reps)*len(allowed))


def controls():
    # Normalized cubic coefficient one, phase factor -i suppressed.
    q=((1,0),(4,0),(-5,0))
    check(sum(weight(z) for z in q)==1)
    check(weight(q[0])+weight(minus(q[0]))+weight((0,0))==0)
    w=[F(4),F(-2),F(-3)]
    dw=sum(w)
    da=F(sum(map(weight,q)),100)
    repair=-2*da/dw
    check(2*da+dw*repair==0 and 2*da-dw*repair!=0)
    check(sum(map(abs,w))!=dw)
    def separated(row):
        return abs(sum(k for k,r in row))>sum(r for k,r in row)
    check(not separated([(3,0),(1,0),(-4,0)]))
    check(not separated([(3,1),(1,1),(-2,0)]))
    check(separated([(3,1),(1,1),(-1,0)]))
    return dict(synthetic_correction=str(repair),exact_zero_excluded=False,touching_excluded=False)


if __name__=="__main__":
    print(json.dumps(dict(counts=count(),controls=controls()),indent=2,sort_keys=True))
