"""EV-MA-011. Conditional majorants and two like-for-like comparisons."""
from fractions import Fraction as F
from math import comb
import json


def need(ok,reason):
    if not ok:
        raise ArithmeticError(reason)


def up(x,digits=3):
    # Round positive coefficients up to a short integer upper bound.
    need(x>=1000,"unexpected scale")
    f=10**(len(str(int(x)))-digits)
    return -(-x//f)*f


def coeff(n):
    # [z^n] (1+z)^4 (a + 4 b/L + 4 c/L^2), L=1-2z-z^2.
    a,b,c=F(18,4000),F(75,40000),F(9375,4000000)
    v=[1,2]
    for j in range(2,n+1):
        v.append(2*v[-1]+v[-2])
    def t(j):
        return (a if j==0 else 0)+4*b*v[j]+4*c*sum(v[i]*v[j-i] for i in range(j+1))
    return sum(comb(4,j)*t(n-j) for j in range(min(n,4)+1))


def energy():
    def scalar(k):
        return (F(1075,10000)*comb(4,k)+F(27,100)*comb(6,k))*173**(k-2)+F(1,4)*comb(4,k)*477**(k-2)+(F(173,16) if k==3 else 0)
    need(31*26*F(45,100)**2<164 and 31*2*F(45,100)**2<13,"node averages")
    e3=up(2*164*173*coeff(3)+scalar(3))
    e4=up(2*13*173**2*10**6*coeff(4)+scalar(4))
    z=F(1,4)
    l=1-2*z-z*z
    need((1+z)**4*(F(18,4000)+4*F(75,40000)/l+4*F(9375,4000000)/l**2)<F(1,4),"positive series")
    # Sum of k M_k R^(k-5) for k>=5 on the larger analytic ball.
    r=F(1,10**12)
    q=4*173*10**6*r
    need(q<1,"tail radius")
    c5=2*13*173**3*10**12*4**4
    b5=up(c5*(5-4*q)/(1-q)**2+5*scalar(5)+6*scalar(6)*r)
    return e3,e4,b5


def bounds(r,flow=F(11,2)):
    need(0<r<=F(1,10**12),"working ball")
    need(flow**2>=30 and F(5,3)**2>F(8,3),"inverse multiplier")
    e3,e4,b5=energy()
    b4=up(4*e4+b5*r)
    m=up(3*e3+b4*r)
    eta=up(23+F(23,10)*m)
    rem=up(11+F(21,10)*m)
    need(11938+rem*r<=12000,"speed")
    # The signed margins are pinned inputs. The 54 units include interval errors.
    d3=F(5,3)*flow**3*10**9
    d4=F(5,3)*flow**4*F(10**18,54)
    k3=up(d3*F(3,10)*e3)
    z=up(d3*2*e3)
    f4=up(F(4,10)*e4+9*k3*e3)
    k40=up(F(9,2)*k3*z)
    k41=up(d4*(F(4,10)*e4+18*k3*e3))
    k4=k40+k41
    h3=up(2*e3+k3)
    h4=up(2*e4+225+k4)
    l5=up(b5/F(10)+3*k3*(b4+31*eta))
    c3=up(f4+r*l5+12000*(900+2*b4))
    c4=up(l5+136*f4+4*k4*(rem+14)+24000*b5)
    need(h3*r+h4*r*r<=F(1,10000),"common equivalence")
    return dict(E3=e3,E4=e4,B5=b5,B4=b4,M=m,angle=eta,velocity=rem,
                K3=k3,Z=z,F4=f4,K40=k40,K41=k41,K4=k4,H3=h3,H4=h4,
                tail5=l5,C3=c3,C4=c4)


def compare(limits,tol):
    c3,c4=limits["C3"],limits["C4"]
    sa,sb=F(7,100),F(110)
    a,b=sa**2,sb**2
    need(0<tol<=F(1,10**23),"tolerance")
    need(F(1,200)-F(1,10000)==a and 12000+F(1,10000)<=b,"equivalence")
    end=sa*tol/sb
    d=F(2*c3,3*c4)/tol
    def sign(u):
        t=u/end
        return d*(1+t+t*t)-t*(1+t)
    def times(u):
        need(0<u<end,"entry")
        t3=a*a/c3*(1/(sb*u)**2-1/(sa*tol)**2)
        t4=2*a*a*sa/(3*c4)*(1/(sb*u)**3-1/(sa*tol)**3)
        t=u/end
        need(t3>0 and t4>0 and t4/t3==d*(1+t+t*t)/(t*(1+t)),"time ratio")
        return t3,t4
    need(0<d<F(2,3),"interior crossing")
    scale=10**42
    l,r=0,int(end*scale)
    need(sign(F(l,scale))>0>sign(F(r,scale)),"bracket")
    while r-l>1:
        m=(l+r)//2
        if sign(F(m,scale))>0:
            l=m
        else:
            r=m
    for x,direction in [(l,1),(r,-1)]:
        s3,s4=times(F(x,scale))
        need((s4-s3)*direction>0,"strict endpoints")
    def interval(x):
        p=int(x*10**10)
        return [str(F(p,10**10)),str(F(p+1,10**10))]
    examples={}
    for j in (30,29):
        s3,s4=times(F(1,10**j))
        examples[str(j)]=dict(T3_floor=str(int(s3)),T4_floor=str(int(s4)),ratio=interval(s4/s3))
    # Relative tolerance R(u)=2 sqrt(b/a) u, i.e. t=1/2.
    rel=F(7*c3,9*c4)*sa/sb
    need(rel<end/2 and d*tol*sa/sb*F(7,6)==rel,"relative")
    return dict(a=str(a),b=str(b),radius=str(tol),entry_end=str(end),d=str(d),
                units="1e-42",crossing=[l,r],relative_crossing=str(rel),examples=examples)


def run():
    r=F(1,10**23)
    c=bounds(r)
    return dict(constants=c,comparison=compare(c,r))


def display(result):
    # Keep large integers exact in readers using binary floating point for JSON.
    out={}
    for name,x in result["constants"].items():
        p=0
        while x and x%10==0:
            x//=10
            p+=1
        out[name]=[x,p]
    return dict(comparison=result["comparison"],constants_as_integer_times_power_of_ten=out)


if __name__=="__main__":
    print(json.dumps(display(run()),sort_keys=True,indent=2))
