"""EV-MA-015. Coverage counts, integer guards and conditional drift estimates."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from collections import Counter
import json


def check(ok):
    if not ok:
        raise ArithmeticError("quartic selection or budget")


def geometry():
    # Construct offset labels from the two physical boxes.
    physical={}
    for b in (1,2):
        for y,z in product(range(-15*b,15*b+1),repeat=2):
            physical.setdefault((y-b,z-b),set()).add(b)
    labels={}
    for i,j in set(physical)|{(-x,-y) for x,y in physical}:
        p,n=physical.get((i,j),set()),physical.get((-i,-j),set())
        labels[i,j]=(tuple(sorted(p)),tuple(sorted(n)),
                     tuple(sorted((i,j))) if 1 in p|n else ())
    names=sorted(set(labels.values()))
    ids={f:i for i,f in enumerate(names)}
    at={q:ids[key] for q,key in labels.items()}
    rev={i:at[-x,-y] for (x,y),i in at.items()}
    check(all(at[y,x]==i and rev[i]==at[-x,-y] for (x,y),i in at.items()))
    axis=at[0,0]
    dims=[]
    for k,(p,n,_) in enumerate(names):
        d=[]
        for h in range(4):
            e,l=divmod(h,2)
            total=sum((3 if b==1 else 1) for b in p+n for t in range(l,15*b+1)
                      if t%2==(e^(b-1)))
            d.append(total-2*int(k==axis and e==1))
        dims.append(d)
    order=[q for q,i in at.items() if names[i][2]]
    check(all(max(map(abs,q))<=16 for q in order))
    reservoir={i for i,f in enumerate(names) if not f[2]}
    # All three pairings of any four allowed components.
    triples=0
    for a,b,c in product(range(-16,17),repeat=3):
        d=-a-b-c
        if abs(d)>16:
            continue
        sums=[abs(a+x) for x in (b,c,d)]
        check(sum(sums)==2*max(map(abs,(a,b,c,d))) and sum(x>16 for x in sums)<=1)
        triples+=1
    bins={}
    for q,r in combinations_with_replacement(order,2):
        x,y=q[0]+r[0],q[1]+r[1]
        if 0<=x<=16 and -x<=y<=x:
            bins.setdefault((x,y),set()).add(tuple(sorted((at[q],at[r]))))
    def sizes(pool):
        return [sum(dims[i][l]*dims[j][l^h] for i,j in pool for l in range(4))
                for h in range(4)]
    counts=Counter()
    for group in bins.values():
        a,b,c,d=sizes(group)
        counts.update(left=a+c,right=b+d,products=a*b+c*d,pairs=len(group))
    left={tuple(sorted((i,j))) for i in reservoir for j in rev}
    right={min((i,j),tuple(sorted((rev[i],rev[j]))))
           for i,j in combinations_with_replacement(sorted(rev),2)}
    a,b=sizes(left),sizes(right)
    check(all(dims[i]==dims[rev[i]] for i in rev))
    return dict(offsets=len(at),order=len(order),labels=len(names),reservoir=len(reservoir),
                scalar_cases=triples,bins=len(bins),order_counts=dict(counts),
                loose_pairs=[len(left),len(right)],left=sum(a),right=sum(b),
                loose_products=sum(a[i]*b[i^1] for i in range(4)))

def bounds(numer,denom):
    # Inherited EV-MA-011/013/014 multilinear bounds.
    check(numer>0 and denom>0)
    R=F("1e-23")
    a,m=F("2.26"),34
    n=2*m*m
    t=m*(2*n+m*m)
    b2,b3,b4=631000,F("3.33e13"),F("4e23")
    c2,c3,c4,c5=273300,F("1.464e13"),F("1.73e23"),F("1.73e35")
    h2,h3,h4=274000,F("1.48e13"),F("1.74e23")
    p2,p3=F("1.94e19"),F("1.34e36")
    check(t==196520)
    check(F(".39")*n+2*m*c2+c3+31*b2<h3)
    check(F(".39")*t+(2*n+m*m)*c2+3*m*c3+c4+31*(b3+m*b2)<h4)
    check((2*n+m*m)*b2+a*(3*m*c3+c4)+71*(b3+m*b2)<b4)
    b5=F("4e35")
    check((2*t+2*m*n)*b2+a*((3*n+3*m*m+m**3*R)*c3+4*m*c4+c5)
          +71*(b4+m*b3+n*b2)<b5)
    f4=F("1.11e42")
    check(b4+2*p2*h3+3*p3*h2<f4)
    # Return rigorous integral upper bounds, rounded up to three digits.
    def up(x):
        y=(x.numerator+x.denominator-1)//x.denominator
        power=10**max(0,len(str(y))-3)
        return (y+power-1)//power*power
    p4=up(F(5,3)*F(11,2)**4*f4*denom/numer)
    check(h2+h3*R<=274001)
    rate=up(b5+2*p2*h4+3*p3*h3+4*p4*274001)
    scale=F(22000,7)
    tau=F("1.68e-56")
    c=F("4.38e43")
    check(tau<2*F(".07")**5/(3*c)*(F(1,110**3)-F(1,220**3)))
    integral=F(220**2-110**2)/c
    check(integral<scale**5*tau)
    angular=up(((1+scale**2)*(p2+R*p3+R**2*p4)+rate*integral)*8/F("3.14"))
    def digits(x):
        z=str(x)
        return z[0]+"."+z[1:3]+"e"+str(len(z)-1)
    return dict(graph=t,shape_tail="1.74e23",chart_tail="4e35",forcing="1.11e42",
                primitive=digits(p4),rate=digits(rate),angle_length=digits(angular))

def tests():
    # Direct residue comparisons near every kind of wrapping boundary.
    mod=1<<64
    pad=4096
    def bucket(u):
        return (u%mod)>>55,((u%mod)>>21)&32767
    trials=0
    for edge in (0,1<<21,1<<36,1<<55,mod-1):
        for offset in (-pad,-1,0,1,pad):
            u=edge+offset
            keys={bucket(u+j) for j in (-pad,0,pad)}
            for d in (-pad,-1,0,1,pad):
                check(bucket(u+d) in keys)
                trials+=1
    # A scalar test of the chart inverse, graph and chain rule by convolution.
    # A=2, graph w=x-3w^2. (1+5w) eta'=7w^2+11w^3+13w^4.
    def mul(a,b):
        return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(5)]
    w=[0,1,0,0,0]
    for _ in range(3):
        sq=mul(w,w)
        w=[int(i==1)-3*sq[i] for i in range(5)]
    w2,w3,w4=w[2:]
    s=mul(w,w)
    t=mul(s,w)
    q=mul(s,s)
    vel=[0]*5
    for i in range(2,5):
        vel[i]=7*s[i]+11*t[i]+13*q[i]-5*mul(w,vel)[i]
    b2,b3,b4=vel[2:]
    check(w4==-3*(2*w3+w2*w2))
    check(b3==14*w2+11-5*b2)
    check(b4==14*w3+7*w2**2+33*w2+13-5*b3-5*w2*b2)
    # Projected model w contributes through 17(w-x)+19w^2+23w^3-29w eta'.
    dx=[2*int(i==1)+17*(w[i]-int(i==1))+19*s[i]+23*t[i]-29*mul(w,vel)[i]
        for i in range(5)]
    h2,h3=dx[2:4]
    check(h2==17*w2+19 and h3==17*w3+38*w2+23-29*b2)
    p2=F(b2,4)
    p3=(b3-2*p2*h2)/6
    f4=b4-2*p2*h3-3*p3*h2
    correction=mul([0,2*p2,3*p3,f4/2,0],dx)
    check(vel==correction)
    for bad in (b4-3*p3*h2,b4-2*p2*h3,f4+5*w2*b2,f4-2*p2*29*b2):
        check(bad!=f4)
    return dict(edges=trials,scalar=str(f4),omissions=4)

def witness(q,h,z,w):
    check(all(sum(v)==0 for v in zip(*q)) and h[0]^h[1]^h[2]^h[3]==1)
    check(all(any(max(abs(2+s*x) for x in p)<=30 for s in (1,-1)) for p in q))
    check(all(0<=r<=8 for r in w))
    d=abs(z[0]+z[1]-z[2]-z[3])
    check(d>sum(w))
    return d-sum(w)


def run():
    # Signed right legs are reversed relative to the physical offsets.
    q=[(0,7),(7,-12),(-9,-4),(2,9)]
    z=[-386397979044623463,391471570887962922,392829534582230162,-387755942738890689]
    a=witness(q,[2,2,2,3],z,[1,1,2,2])
    b=witness([(13,23),(-15,5),(-4,-16),(6,-12)],[2,3,3,3],
              [386300444487961341,390183337442861451,387180761921281030,389303020009541739],
              [1,1,2,1])
    for bad in (lambda:witness(q,[2]*4,z,[1]*4),
                lambda:witness(q[:3]+[(2,8)],[2,2,2,3],z,[1]*4),
                lambda:witness(q,[2,2,2,3],z,[4,4,3,3]),lambda:bounds(0,10**18)):
        try:
            bad()
        except ArithmeticError:
            continue
        raise AssertionError("invalid test accepted")
    # Global coverage of the close centers and support minima is an input.
    floor=min(a,b,4097-32)
    geo=geometry()
    return dict(geometry=geo,products=geo["loose_products"]+geo["order_counts"]["products"],
                slacks=[a,b],floor=floor,grid=10**18,checks=tests(),rejected=4,
                constants=bounds(floor,10**18))


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
