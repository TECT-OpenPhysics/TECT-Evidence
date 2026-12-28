"""EV-MA-007. Exact inventory and algebra controls, without the EXCH solver."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json


def check(condition):
    if not condition:
        raise ValueError("control failed")


def counts(K):
    # Start with the physical Fourier boxes. Enumerate the cosine and sine
    # coefficients for each positive axial frequency exactly once per kind.
    rows=Counter()
    for t,mult in ((1,3),(2,1)):
        for y,z in product(range(-t*K,t*K+1),repeat=2):
            u=(y-t,z-t)
            pair=min(u,(-u[0],-u[1]))
            for k in range(t*K+1):
                e=(k+t-1)%2
                rows[pair,e,"cos"]+=mult
                if k:
                    rows[pair,e,"sin"]+=mult
    axis=small=large=0
    sizes=Counter()
    sides=set()
    for (q,e,parity),n in rows.items():
        i,j=q
        m=i*i+j*j
        if not m:
            axis+=2*n
            continue
        sides.add(q)
        sizes[str(n)]+=1
        if m<16:
            small+=2*n
        else:
            check(m-2*abs(i+j)>=4 and m<=2048)
            large+=2*n
    total=axis+small+large
    check(total==2*(3*(2*K+1)**3+(4*K+1)**3))
    return dict(total=total,axis=axis,small=small,large=large,pair_count=len(sides),
                paired_blocks=sum(sizes.values()),complex_sizes=dict(sizes))


def cases():
    # D=diag(1,-1), H=[[a,b],[b,c]], G=H-alpha D.
    # The generator is -i D H. For each case check its discriminant.
    result=[]
    for a,b,c,alpha in ((0,1,4,-2),(0,1,0,0)):
        x,y=a-alpha,c+alpha
        check(a*c-b*b<0)
        disc=(a+c)**2-4*b*b
        positive=(x>0 and x*y>b*b)
        check(x*b-b*c==b*a-y*b)  # G D H symmetric
        check(positive==(disc>0))
        if positive:
            check(x*b+b*c!=b*a+y*b)  # G H is not symmetric
        result.append([a,b,c,alpha,disc,positive])
    # Synthetic imbalance on the two single-axis low lines and the corner.
    imbalance=F(5,7)
    L=28
    rows=[(-2,0,imbalance/2),(0,-2,imbalance/2),(L,L,imbalance/L)]
    check(all(sum(row[k]*row[2] for row in rows)==0 for k in (0,1)))
    check(sum(row[0]*row[2] for row in rows[:-1])!=0)
    return result


if __name__=="__main__":
    print(json.dumps(dict(inventory=counts(15),diagnostics=cases()),sort_keys=True,indent=2))
