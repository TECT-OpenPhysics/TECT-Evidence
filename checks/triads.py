"""EV-MA-014. Full offset counts, supplied gap witnesses and rational bounds."""
from itertools import product
from fractions import Fraction as F
import json


def check(ok):
    if not ok:
        raise ArithmeticError("cubic drift control")


def sectors(l):
    # l=1 for the axial rate, l=0 for the quadratic shape response
    return [(i,j,k) for i,j,k in product(range(4),repeat=3)
            if (i//2+j//2+k//2)%2==1 and (i+j+k)%2==l]


def count():
    side={}
    for b in (1,2):
        for y,z in product(range(-15*b,15*b+1),repeat=2):
            side.setdefault((y-b,z-b),set()).add(b)
    points=set(side)|{(-x,-y) for x,y in side}
    key={}
    for x,y in points:
        pos=side.get((x,y),set())
        neg=side.get((-x,-y),set())
        key[x,y]=(tuple(sorted(pos)),tuple(sorted(neg)),
                  (min(x,y),max(x,y)) if 1 in pos|neg else ())
    names=sorted(set(key.values()))
    ids={f:i for i,f in enumerate(names)}
    at={q:ids[f] for q,f in key.items()}
    reverse={i:at[-x,-y] for (x,y),i in at.items()}
    check(all(reverse[i]==at[-x,-y] for (x,y),i in at.items()))
    axis=at[0,0]
    # Choose outer offsets first. The middle one is forced.
    classes=[set() for _ in range(3)]
    raw=[0,0,0]
    for (x,y),a in at.items():
        for (s,t),c in at.items():
            if x>s or (x==s and y>t):
                continue
            m=(-x-s,-y-t)
            if (x,y)<=m<=(s,t) and m in at:
                b=at[m]
                f=tuple(sorted((a,b,c)))
                g=tuple(sorted((reverse[a],reverse[b],reverse[c])))
                j={0:0,1:1,3:2}[f.count(axis)]
                raw[j]+=1
                classes[j].add(min(f,g))
    dims=[]
    for d,(p,n,_) in enumerate(names):
        row=[]
        for h in range(4):
            parity,sine=divmod(h,2)
            size=0
            for b in p+n:
                size+=(3 if b==1 else 1)*sum(k%2==(parity^(b-1))
                                              for k in range(sine,15*b+1))
            row.append(size-2*int(d==axis and h>=2))
        dims.append(row)
    check(dims[axis]==[78,72,78,76])
    shape=[sectors(0),sectors(1)]
    tests=[sum(sum(dims[a][i]*dims[b][j]*dims[c][k] for i,j,k in ss)
               for group in classes for a,b,c in group) for ss in shape]
    check(len(shape[0])==len(shape[1])==16 and set(shape[0]).isdisjoint(shape[1]))
    return dict(offsets=len(points),labels=len(names),unordered=raw,
                classes=list(map(len,classes)),sectors=16*sum(map(len,classes)),
                volumes=tests)


def strict(x):
    check(x>0)
    return x


def slack(a,b,c,r):
    return strict(abs(a+b+c)-sum(r))


def bounds(gap):
    # Inherited norm estimates and the EV-MA-013 quadratic primitive.
    radius=F("1e-23")
    g,d,c=F("2.26"),F("1.45"),31
    e3,e4,t4,t5=91100,F("3.66e12"),F("1.47e13"),F("1.73e23")
    b,b3,b4=631000,F("3.33e13"),F("4e23")
    p2=F("1.94e19")
    check(d*16+g*3*e3<b and g*c<71)
    check(226<(34*F(".445"))**2 and F(".39")*34<14)
    q=2*34**2
    check(q==2312 and F(".39")*q<902)
    check(68*b+g*4*e4+71*b<b3)
    check(b*(2*q+34**2)+g*(102*4*e4+t5)+71*(34*b+b3)<b4)
    h2,h3=274000,F("1.48e13")
    check(14+3*e3<h2 and 902+68*3*e3+t4+c*b<h3)
    f3,p3,r4=F("1.064e25"),F("1.34e36"),F("2.33e42")
    check(b3+2*p2*h2<f3)
    check(F(5,3)*F(11,2)**3*f3*10**18/strict(gap)<p3)
    check(b4+2*p2*h3+3*p3*576014<r4)
    scale,tau=F(22000,7),F("1.68e-56")
    check(tau<2*F(".07")**5/(3*F("4.38e43"))*(F(1,110**3)-F(1,220**3)))
    rate=r4*scale**4*tau
    alpha=rate+2*scale*(p2*radius+p3*radius**2)
    lo=F("3.14")/8
    check(rate<10*lo and alpha<13*lo and alpha+1100000*scale<8810000000*lo)
    return dict(graph=q,angular_tail="4e23",shape_tail="1.48e13",forcing="1.064e25",
                primitive="1.34e36",rate="2.33e42",tau="1.68e-56",
                length_per_initial_norm=[10,13,8810000000])


def run():
    # Supplied closest centers. The global minimality is an input.
    a,b=-4667747305313014366775,391377690680508531
    last=[4667355927621275431841,4667355927620121011176]
    gaps=[slack(a,b,z,[1,1,1]) for z in last]
    offsets=[(16,15),(-5,-3),(-11,-12)]
    check(all(sum(c)==0 for c in zip(*offsets)))
    check(all(x*x+y*y>=16 for x,y in offsets))
    check((2,2,3) in sectors(1) and (2,2,3) not in sectors(0))
    # Scalar substitution tests for the two often omitted derivatives.
    x,lin,h,v,u=F(2),F(-3),F(7),F(11),F(5)
    p=v/(2*lin)
    z=(u-2*p*h)/(3*lin)
    check(2*p*lin==v and 3*z*lin+2*p*h==u and 3*z*lin!=u)
    check((v*x**2+u*x**3)-2*p*x*(lin*x+h*x*x)-3*z*x*x*(lin*x+h*x*x)==-3*z*h*x**4)
    for task in (lambda:slack(2,3,-6,[0,1,0]),lambda:bounds(0),
                 lambda:bounds(gaps[0]),lambda:check((0,1,3) in sectors(1))):
        try:
            task()
        except ArithmeticError:
            continue
        raise AssertionError("failed negative control")
    return dict(geometry=count(),slacks=gaps,constants=bounds(gaps[1]),rejections=4)


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
