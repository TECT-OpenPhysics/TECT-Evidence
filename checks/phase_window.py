"""EV-MA-017. Rational budget and mode inventory on supplied interval data."""
from fractions import Fraction as F
from itertools import product
import json


def need(ok,why):
    if not ok:
        raise ArithmeticError(why)


def modes():
    # q, first frequency index, second frequency index, sine bit
    v=[(1,1,0,0),(-1,0,1,1),(-1,-1,0,0),(1,0,-1,1)]
    sets={}
    for n in range(2,6):
        S=set()
        for row in product(v,repeat=n):
            q,i,j,h=map(sum,zip(*row))
            need(q==i-j and j%2==h%2,"frequency and reflection")
            if (n==3 and q==1) or (n!=3 and q==0 and h%2==1):
                S.add((i,j,h%2))
        sets[n]=sorted(S)
    need(sets[2]==sets[4]==[(-1,-1,1),(1,1,1)] and not sets[5],"angle")
    need(sets[3]==[(-1,-2,0),(0,-1,1),(1,0,0),(2,1,1)],"shape")
    need(len({j for i,j,h in sets[3]})==4,"unique harmonics")
    return {str(n):[list(t) for t in group] for n,group in sets.items()}


def run():
    # Input bounds from the preceding angular and shape calculations.
    group=6
    gap=F(1,10**9)
    q=10**17
    h2=274000
    need(F(5,3)*group**3*h2/gap<q,"quadratic change")
    need(148*10**11+2*q*h2<10**23,"cubic tensor")
    rho=F(1,10**13)
    w=2*rho
    need(rho+34*w*w<w and 68*w<1,"graph")
    c3=1464*10**10
    c4=173*10**21
    b=(631000*w*w+F(226,100)*(c3*w**3+c4*w**4))/(1-71*w)
    H=(14+273300)*w*w+c3*w**3+c4*w**4+31*w*b
    need(b<3*rho*rho*10**6 and H<2*rho*rho*10**6,"analytic sums")
    p2,p3=2*10**19,2*10**36
    need(H*(1+2*q*rho)<F(1,10**15),"transformed tail")
    need(b+(2*p2*rho+3*p3*rho**2)*H<F(1,10**8),"angular tail")

    # Local data assumed by this excerpt.
    M=3
    single=2*F(8,100)*6*M*F(3,2)
    need(single<5 and 15*6+2*12*5*2<10**4,"initial second coefficient")
    u=F(1,10**30)
    need(10**10*u**2<1 and (F(9,100)-M*u*u)*10**10>10**8,"charge")
    J=10**4+10**10*u*u
    gen=31
    row=F(226,100)
    eta=10**5
    err=row*(gen*eta*J+F(1,2)*(gen*eta)**2)
    need(row*gen*(J+gen*eta)*u*u<F(1,2) and
         row*J+err*u*u<eta and err<10**14,"initial chart")
    need(J+gen*eta<10**7 and 2*gen*eta<10**7,"initial components")

    # Spectral projections and shifted divisors.
    need(3*68*u*u<gap/2,"detuning")
    osc=8*124*group*8*10**23*4/gap
    need(osc<10**39,"integrated nonresonant forcing")

    # Each factor (1+C) is bounded by exp(C).
    g3,g4,g5=10**23,10**37,10**50
    lip=group*48*g3
    a0=10**45
    a1=10**26
    b0=10**120
    b1=10**27
    static=16*q+group*(10**7+16*q)
    forcing=group*256*g4
    need(static+forcing<a0 and lip+1<a1,"axial Gronwall")
    initial=8*q*a0+group*(10**7+8*q*10**7)+10**39
    rem=group*(12*g3*a0*a0+256*g4*a0+1024*g5)
    need(initial+rem<b0 and 2*a1+lip+1<b1,"transverse Gronwall")
    need(2+F(1,10)+F(1,100)<4,"continuation")

    # Below, each coefficient is relative to K(C)^2.
    endpoint=p2*7+3*p3*16
    higher=10**44*(4*4**3+6*16)+5*10**57*4**4+10**70*4**6
    primitive=4*16*10**44/F(78,100)
    need(10**14+2*endpoint+primitive+higher<10**80,"final budget")
    # Rounded inputs, in units of 10^-9.
    inputs={"r":[1755923,1755924],"total":[67339612897,67339612898],
            "omega":[786874836,786874837]}
    r0,r1=inputs["r"]
    d0,d1=inputs["total"]
    need(67*10**9<d0<d1<68*10**9 and
         F(22,7)/67+F(22,7)*u*u/F(78,100)<F(1,20),"return time")
    need(68*F(22,7)/F(78,100)<280,"rounding")
    need(4*r0>7*10**6 and r1*280**2*u*u+2*F(1,10)<4*r0-7*10**6,
         "two predictions separated on narrower band")
    return dict(inputs=inputs,labels=modes(),constant_power=120,exponent_scale=b1,
                angular_power=80,return_amplitude_nano=[4*r0,4*r1],
                contrast="greater than 0.007 times squared amplitude in the stated band")


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
