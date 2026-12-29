"""EV-MA-012. Conditional arithmetic for a clipped inverse and its restored bands."""
from fractions import Fraction as F
import json

# Upper sums in units of 1e24. Each row covers just the next decade.
# (upper cutoff, scan hits, offset lifts, direct, virtual)
bands=[(100,11,12,299,20),(1000,63,84,95,9),(10000,662,825,163,16),
       (100000,11741,20196,149,18),(1000000,486383,2745585,191,23)]
# Raw components in units of 1e-10, each row gives lower, upper, absolute error.
vertices=[(-281483324,-281483320,50490026),(-281288141,-281288137,15179722)]
R=F(1,10**23)
C3=623*10**19
previous=812*10**45

def need(ok,reason):
    if not ok:
        raise ArithmeticError(reason)

def up(x):
    unit=10**(len(str(int(x)))-3)
    return -(-x//unit)*unit

def decimal(n):
    s=str(n).rstrip("0")
    return [int(s),len(str(n))-len(s)]

def run():
    intervals=[[l-e,r+e] for l,r,e in vertices]
    need(all(-340000000<l<=r<-220000000 for l,r in intervals),"sign")
    need(F(34,1000)*4/24<F(6,1000),"polarization")
    flow=F(11,2)
    f4=622*10**19
    k3=758*10**13
    k40=173*10**31
    e3,e4=91100,366*10**10
    l5,b5,velocity=335*10**27,173*10**21,576000
    near=8*24*flow**4*F(6,1000)*F(10**18,54)
    results=[]
    for cut,hits,lifts,direct,via in bands:
        need(hits>0 and lifts>=hits and direct>0 and via>0,"band")
        near+=96*flow**4*(direct+3*via)*10**24
        far=F(5,3)*flow**4*F(10**18,cut)*(F(2,5)*e4+18*k3*e3)
        k41=up(far+near)
        k4=k40+k41
        h4=up(2*e4+225+k4)
        need(759*10**13*R+h4*R**2<F(1,10000),"common ball")
        c4=up(l5+136*f4+4*k4*(velocity+14)+24000*b5)
        results.append(dict(cut=cut,near=decimal(up(near)),far=decimal(up(far)),
                            K41=decimal(k41),H4=decimal(h4),C4=decimal(c4)))
    need(sum(a[1] for a in bands)==498860 and sum(a[2] for a in bands)==2766702,"inventory")
    need(c4==min(r["C4"][0]*10**r["C4"][1] for r in results),"preferred cut")
    end=R*7/11000
    floor=F(C3,c4)/R
    need(floor>1 and F(C3,previous)/R<1,"order")
    def times(eps,c):
        X,Y=110*eps,F(7,100)*R
        need(0<X<Y,"entry")
        a=F(49,10000)
        t3=a**2*(X**-2-Y**-2)/C3
        t4=2*a**2*F(7,100)*(X**-3-Y**-3)/(3*c)
        z=X/Y
        need(t4/t3==F(2*C3,3*c)/R*(1+1/(z+z*z)),"ratio")
        return t3,t4
    for i in (0,1):
        eps=F(3254964278526+i,10**42)
        x,y=times(eps,previous)
        need((y-x)*(-1)**i>0 and times(eps,c4)[1]>x,"previous crossing")
    samples=[]
    for eps in (R/10**6, R/10**4, end*999999/10**6):
        t,v=times(eps,c4)
        w=times(eps,previous)[1]
        need(v/t>floor and w<t and v/w==F(previous,c4),"direct times")
        samples.append([str(eps),str(int(t)),str(int(w)),str(int(v)),str(v/t)])
    return dict(raw_units_1e_10=intervals,certificates=results,entry=str(end),
                gain=str(F(previous,c4)),ratio_infimum=str(floor),examples=samples)

if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
