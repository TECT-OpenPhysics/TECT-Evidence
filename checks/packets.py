"""Rational bounds for three separations, using the cubic for cos(2*pi*j/9)."""
from fractions import Fraction as Q
import json


def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def root(j):
    # 8x^3-6x+1 vanishes for j=2,4. Its third root is in (1/2,1).
    if j==3:
        return (Q(-1,2),)*2
    def f(x):
        return 8*x**3-6*x+1
    l,h=(Q(0),Q(1,2)) if j==2 else (Q(-1),Q(-1,2))
    need(f(l)*f(h)<0,"isolate")
    for _ in range(70):
        m=(l+h)/2
        if f(l)*f(m)<0:
            h=m
        else:
            l=m
    return l,h


def bin6(j,cut):
    # Evaluate the midpoint with a derivative bound for the whole interval.
    n=9
    def value(x):
        a,b=Q(1),x
        out=Q(1)
        for k in range(1,n):
            count=sum(abs(t+k)<=cut for t in range(-4,5))
            out+=2*Q((n-k)*count,n*n)*b
            a,b=b,2*x*b-a
        return out
    l,h=root(j)
    mid=(h+l)/2
    error=(h-l)*sum(k*k for k in range(1,n))
    x=value(mid)
    if cut==12:
        need(abs(x)<=error,"unprojected zero")
        return [0,0]
    floor=(10**6*(x-error))//1
    need(floor<=10**6*(x-error)<=10**6*(x+error)<floor+1,"integer bin")
    if cut==4:
        need(abs(2*n*(1-mid)*x-4)<=4*n*error+2*n*(h-l),"overlap identity")
    return [floor,floor+1]


def run():
    rows=[dict(steps=j,overlap=bin6(j,4),local=bin6(j,6),unprojected=bin6(j,12))
          for j in (2,3,4)]
    for a,b in zip(rows,rows[1:]):
        need(a["overlap"][0]>b["overlap"][1],"overlap decreases")
        need(a["local"][1]<b["local"][0],"point response increases")
    return dict(scale=10**6,rows=rows,
                scope="Direct cubic packet identity only. No nonlinear evolution or physical calibration.")


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
