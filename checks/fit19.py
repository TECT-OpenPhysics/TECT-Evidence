"""EV-MA-019. Exact controls and bounds given four input enclosures."""
from fractions import Fraction as F
import json


def check(ok):
    if not ok:
        raise ArithmeticError("EV-MA-019")


def run():
    # Coordinates use orthonormal sine and cosine waves.
    # Reference cos(2u) + cos(4u) in that convention has tangent (2,4).
    def fit(b):
        x,y=b
        a=F(2*x+4*y,20)
        return [str(a),str((x-2*a)**2+(y-4*a)**2)]
    controls=[fit(b) for b in [(2,4),(4,-2),(6,2),(2,0)]]
    check(controls==[["1","0"],["0","20"],["1","20"],["1/5","16/5"]])
    # Angular shift derivative is positive on the translation tangent.
    # Supplied bounds for 1e9 times each norm and 1e18 times the cross product.
    inputs=dict(tangent=[6518244797,6518244798,10**9],
                cross=[1734407555,1734407556,10**9],
                even=[12513677505,12513677506,10**8],
                odd=[329875022,329875023,10**9])
    def interval(key):
        a,b,d=inputs[key]
        return F(a,d),F(b,d)
    n,N=interval("tangent")
    m,M=interval("cross")
    a,A=interval("even")
    b,B=interval("odd")
    lo,hi=m/N**2,M/n**2
    lower,upper=b**2-M**2/n**2,B**2-m**2/N**2
    share=m**2/(N*B)**2
    top=M**2/(n*b)**2
    check(F("0.00352")<F("0.04082158")<lo<hi<F("0.04082159")<F("0.14436"))
    check(F("0.6506420")<share<top<F("0.6506421"))
    check(F("0.19497761")**2<lower<upper<F("0.19497763")**2)
    check((A+B)*F("1e-9")<F("5e-7") and 1<n<N<1000)
    # Taylor estimates for the full density. Divide the error by K exp(T/10).
    check(2*8*F("4e-5")*F("7.5")<1)
    check(8*F("7.5")**2+2*8*F("4e-5")*173*11<10**4)
    check(10**72+4*10**4+10**74+30+60<10**80)
    # d <= 1e-6 sigma^2, sigma^2 <= 1e-242, R sigma^2 <= 1e-42.
    check(F(22,7)/(2*F("5.64e-10"))<3*10**9)
    check(60*(10**9+3*10**9)*F("1e-248")<F(1,2))
    check(240*F("1e-12")*10**18<10**9*10**200)
    check(360*F("1e-12")*10**9<10**200)
    err=2*F("1e-42")*10**9
    check(F("125.13677")<a-err and A**2+upper<(F("125.13693")-err)**2)
    def box(x,y,scale):
        return [int(x*scale),int(y*scale)+1,scale]
    return dict(inputs=inputs,controls=controls,beta=box(lo,hi,10**8),
                oscillatory_share=box(share,top,10**7),
                odd_remainder_squared_scaled=box(lower,upper,10**8),
                rms_over_sigma_squared_times_1e9=["125.13677","125.13693"],
                status="conditional arithmetic")


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
