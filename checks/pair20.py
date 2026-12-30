"""EV-MA-020. Conditional half-period fit bounds and exact two-wave controls."""
from fractions import Fraction as F
import json


def check(ok):
    if not ok:
        raise ArithmeticError("EV-MA-020")


def controls():
    # Orthonormal cosine amplitudes (1,1) on waves 2 and 4.
    # Earlier odd amplitudes B, later -B, common even perturbation.
    p=(2,4)
    def projection(b):
        y=[-2*v for v in b]
        g=F(sum(i*j for i,j in zip(y,p)),20)
        rem=sum((v-g*u)**2 for v,u in zip(y,p))
        return [str(g),str(rem)]
    tests=[projection(b) for b in [(2,4),(4,-2),(6,2),(0,0)]]
    check(tests==[["-2","0"],["0","80"],["-2","80"],["0","0"]])

    # Static-fit angles +/-x/2 need not give the exact pair fit by subtraction.
    # z=tan(x/2). Orthogonal sine and cosine coefficients are real.
    z=F(1,10**7)
    c,s=(1-z*z)/(1+z*z),2*z/(1+z*z)
    r=1+F(1,10**6)
    b=(r+4*c)*s/c
    check(c*c+s*s==1 and r*s-b*c+4*s*c==0)
    check((r-1)**2+b*b<F(1,10**10) and 0<z<F(1,1000))
    u,v=c*c-s*s,-2*s*c
    defect=(r*r-b*b)*v+2*r*b*u+4*v*u
    check(defect!=0)
    check(((r*r-b*b)*(-v)-2*r*b*u-4*v*u)==-defect)
    return tests,1 if defect>0 else -1


def run():
    # Supplied strict moment bounds from the whole-density calculation.
    inputs=dict(beta=[408215812,408215813,10**10],
                length=[103951303,103951304,10**9],
                odd=[329875022,329875023,10**18],
                left=[194977618,194977619,10**18],
                share=[650642028,650642029,10**9])
    def bounds(k):
        a,b,d=inputs[k]
        return F(a,d),F(b,d)
    def twice(k):
        a,b,d=inputs[k]
        return [2*a,2*b,d]
    # Divide curvature errors by n^2 epsilon, where epsilon=s^2.
    e=F("1e-242")
    rho=F("1e-42")  # upper bound for R epsilon
    d=F("1e-6")
    inv=10**9
    deg=60
    check(F("5.64e-10")-d*e>F("5e-10"))
    loc=4*10**9
    check(F(22,7)/(2*F("5e-10"))<loc)
    k=deg*d*inv
    curvature=2*k+k*k*e+deg*loc*2*d
    check(curvature<10**6 and 10**6*e<F(1,2) and 2*(1+k*e)<3)
    ang=k+3*10**6
    field=ang+3*k+30*9*2*d*inv
    check(ang<4*10**6 and field<5*10**6)
    check(4*10**6*2*d*inv+2*240*(d*inv)**2<9*10**9)
    check(5*10**6*2*d<10**200)
    beta,_=bounds("beta")
    b,_=bounds("odd")
    l,L=bounds("left")
    a,A=bounds("share")
    # Certified comparison excluding an explicitly small neighborhood of nodes.
    floor=F("1e-20")
    check(2*beta*floor>3*inv*rho and 2*l*floor>3*rho and 2*b*floor>2*rho)
    loss=5*rho/(floor*b)
    check(a-loss>F("0.650642027") and A+loss<F("0.650642030"))
    check(3*(4*L+3*rho)<F("1e-8"))
    check(2*beta-3*inv*rho>F("0.08164316") and 2*l-3*rho>F("3.8995523e-10"))
    check(F(22,7)/F(".786")<4)
    cases,defect=controls()
    return dict(inputs=inputs,angle_magnitude=twice("beta"),length_magnitude=twice("length"),
                rms_coefficient=twice("left"),controls=cases,subtraction_defect_sign=defect,
                sign_at_positive_crest="negative",node_ratio="undefined for identical profiles",
                conditional_fit_share=["0.650642027","0.650642030"],
                minimum_abs_cosine="1e-20",status="conditional arithmetic")


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
