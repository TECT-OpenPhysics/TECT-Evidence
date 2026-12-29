"""EV-MA-010. Rebuild the quartic inventory. No spectral data are assumed here."""
from fractions import Fraction as F
from itertools import product
import json


def need(ok):
    if not ok:
        raise ArithmeticError("quartic control")


def inventory():
    sides={}
    for b in (1,2):
        for y,z in product(range(-15*b,15*b+1),repeat=2):
            sides[y-b,z-b]=sides.get((y-b,z-b),0)|b
    qs=set(sides)|{(-i,-j) for i,j in sides}
    ids={}
    labels={}
    sizes={}
    weight={}
    sector={}
    for b in (1,2):
        sector[b]=[sum((k+b-1)%2==e for k in range(s,15*b+1))*(3 if b==1 else 1)
                   for e,s in product(range(2),repeat=2)]
    for i,j in sorted(qs):
        u,v=sides.get((i,j),0),sides.get((-i,-j),0)
        signature=(u,v,tuple(sorted((i,j))) if (u|v)&1 else ())
        k=ids.setdefault(signature,len(ids))
        labels[i,j]=k
        t=(i+j if i*i+j*j<16 else 0)
        need(weight.setdefault(k,t)==t)
        sizes[k]=sum(sum(sector[b]) for m in (u,v) for b in (1,2) if m&b)
    # All possible total offsets from a pair with at least one active leg.
    shifts={(max(abs(i+r),abs(j+s)),(min(abs(i+r),abs(j+s)) if (i+r)*(j+s)>=0
                                       else -min(abs(i+r),abs(j+s))))
            for (i,j),a in labels.items() if weight[a] for r,s in qs}
    groups=pairs=active=keys=queries=0
    for x,y in shifts:
        seen=set()
        for (i,j),a in labels.items():
            b=labels.get((x-i,y-j))
            if b is not None:
                seen.add((min(a,b),max(a,b)))
        selected={p for p in seen if weight[p[0]]+weight[p[1]]}
        if not selected:
            continue
        groups+=1
        pairs+=len(seen)
        active+=len(selected)
        keys+=sum(sizes[a]*sizes[b] for a,b in selected)
        queries+=sum(sizes[a]*sizes[b] for a,b in seen)
    hh=list(product(range(2),repeat=2))
    for v in product(hh,repeat=4):
        allowed=all(sum(a[j] for a in v)%2==0 for j in (0,1))
        a,b,c,d=[2*e+s for e,s in v]
        need(allowed==((a^b)==(c^d)))
    return dict(offsets=len(qs),oriented_labels=len(ids),groups=groups,pairs=pairs,
                nonzero_pair_weight=active,insertions=keys,queries=queries)


def controls():
    a=F(3,100)
    for u,v in [(F(7),F(-7)),(F(-3),F(5)),(F(1,3),F(-1,3)+F(1,10**20))]:
        # Factor out the common bracket, use i times a real coefficient for K4.
        ordered=-2*a/u-2*a/v
        repair=2*a/(u*v)
        need(ordered+(u+v)*repair==0)
        need((ordered==0)==(u+v==0))
    def separated(x,y,r,s):
        return abs(x-y)>r+s
    need(not separated(9,9,0,0) and not separated(-3,4,4,3))
    need(separated(-3,5,4,3))
    return dict(resonant_pair=0,touching_separated=False,parity_tests=256)


if __name__=="__main__":
    print(json.dumps(dict(inventory=inventory(),controls=controls()),sort_keys=True,indent=2))
