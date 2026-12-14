"""EV-ST-014. Standalone identities for two specified Fourier profiles."""
import json
from sympy import (Matrix, Rational as R, Symbol, I, binomial, cancel,
                   diff, expand, symbols, trace)


def require(test,label):
    if not test:
        raise ArithmeticError(label)


def mean(p,x):
    # The mean of cos(theta)^j on a circle.
    P=expand(p).as_poly(x)
    return sum(v*binomial(j,j//2)/2**j for (j,),v in P.terms() if j%2==0)


def check():
    a,b=symbols("a:3",real=True),symbols("b:3",real=True)
    A=Matrix(a)
    B=Matrix(b)
    # A phase along the vector cannot change its projective metric.
    h=Symbol("h",real=True)
    X=A+I*B
    Y=Matrix(symbols("d:3",real=True))+I*Matrix(symbols("e:3",real=True))
    def gram(U,V):
        return (U.H*U)[0]*(V.H*V)[0]-(U.H*V)[0]*(V.H*U)[0]
    require(expand(gram(X,Y+I*h*X)-gram(X,Y))==0,"phase derivative")
    # Quotient rule in the two-dimensional frame at a point.
    r,y,z,d,e=symbols("r y z d e",real=True)
    U=Matrix([r,0,0])
    W=Matrix([y+I*z,d,e])
    rho=(U.H*U)[0]
    T=(W*U.H+U*W.H)/rho-U*U.H*((U.H*W+W.H*U)[0])/rho**2
    require(cancel(trace(T*T)/2-gram(U,W)/rho**2)==0,"projector derivative")
    c=Symbol("c",real=True)
    g=4*c**3-3*c
    wr=c*diff(g,c)-g
    shape=expand((1-c*c)*wr**2)
    require(expand(shape-64*c**6*(1-c*c))==0,"Wronskian")
    require(expand(A.dot(A)*B.dot(B)-A.dot(B)**2-sum(x*x for x in A.cross(B)))==0,
            "real Gram check")
    x=Symbol("x",real=True)
    weighted=64*x**3*(1-x)
    require(expand(diff(weighted,x)-64*x**2*(3-4*x))==0,"peak")
    peak=weighted.subs(x,R(3,4))
    avg=mean(shape,c)
    require(peak/avg==R(27,10) and mean(c*c,c)==R(1,2),"peak to mean")
    # |b| <= |a|/10 implies 7/10 <= |a+(4c^2-3)b|/|a| <= 13/10.
    lower=R(3,4)*64*(R(7,13))**4
    require(lower>4,"unweighted slab contrast")
    # A pair of opposite shifts gives a phase-dependent squared derivative.
    co,si=symbols("co si",real=True)
    Z=A*(co+I*si)-B*(co-I*si)
    ans=(A.dot(A)+B.dot(B))*(co**2+si**2)-2*A.dot(B)*(co**2-si**2)
    require(expand((Z.H*Z)[0]-ans)==0,"two shifts")
    require(gram(U,2*U)==0 and gram(U,I*U)==0,"collinear controls")
    return dict(projector_metric=True,common_phase_invariant=True,
                angular_shape="64 cos^6(theta) sin^2(theta)",
                shape_mean=str(avg),shape_peak=str(peak),peak_to_mean=str(peak/avg),
                direction_slab_factor_lower=str(lower),opposite_shift_cross_term_verified=True,
                domain="Projective density requires nonzero order norm. Weighted density is regular.")


if __name__=="__main__":
    print(json.dumps(check(),indent=2,sort_keys=True))
