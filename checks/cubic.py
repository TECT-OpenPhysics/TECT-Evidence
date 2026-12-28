"""EV-MA-008. Rational consequences of declared response bounds."""
from fractions import Fraction as F
import json


def require(ok):
    if not ok:
        raise ArithmeticError("failed control")


def offsets(q):
    return [[max(abs(b+sign*k) for k in q)<=15*b for sign in (1,-1)] for b in (1,2)]


def mean(a,M,R,g):
    # Four quarter-turns integrate every quadratic in sine and cosine.
    samples=[(1,0),(0,R),(1,0),(0,R)]
    raw=sum(2*a*M*(g*(3*x+z)-(x+z)) for x,z in samples)/4
    require(raw==a*M*((3+R)*g-(1+R)))
    return raw


def test():
    require(offsets((20,-20))==[[False,False],[True,True]])
    require(offsets((10,-10))[0]==[True,True])
    require(offsets((30,-30))[1]==[False,False])
    # Outward inputs from the finite interval computation.
    c=F(".386")
    S=F(".064")
    U=F(".047")
    M0,M1=F(".693"),F(".694")
    R1=1+2*S*S/c
    lo,hi=mean(1,M1,R1,-U),mean(1,M0,F(1),U)
    require(U<F(1,2) and F("-1.54")<lo<hi<F("-1.25"))
    values=[]
    for m in (M0,M1):
        for r in (F(1),R1):
            for g in (-U,U):
                z=mean(1,m,r,g)
                require(lo<=z<=hi and mean(0,m,r,g)==0 and mean(-1,m,r,g)==-z)
                values.append(z)
    require((min(values),max(values))==(lo,hi))
    require(mean(1,M1,F(1),F(1,2))==0)
    require(mean(1,M1,F(1),F(3,5))>0)
    return dict(offset=[20,-20],axial_modes=2*30+1,exact_rate_bounds=[str(lo),str(hi)],
                corners=len(values),zero_phase=0,reversed_sign="positive",resonance=[0,1,-1])


if __name__=="__main__":
    print(json.dumps(test(),indent=2,sort_keys=True))
