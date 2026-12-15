"""EV-ST-019. Symbolic tests of the conditional opposing-momentum argument."""
import json
import sympy as s


def need(test,name):
    if not test:
        raise ArithmeticError(name)


def check():
    # Symmetric response matrix with both signs.
    x=s.symbols("x:2")
    a,b,c=s.symbols("a b c")
    p=s.Matrix(x[:2])
    L=s.Matrix([[a,b],[b,c]])
    w=L.inv()*p
    S=p.dot(w)
    for u in [*x[:2],a,b,c]:
        need(s.cancel(S.diff(u)-2*p.diff(u).dot(w)+w.dot(L.diff(u)*w))==0,"response")
    sig,k,z=s.symbols("sigma k z",real=True,nonzero=True)
    speed=z/sig-k*z**3/sig**4
    restored=sig*speed+k*speed**3
    need(s.series(restored-z,z,0,5).removeO()==0,"inverse slope")
    # Shape frequency 5 and side frequency 2 give a common period.
    tau=s.symbols("tau",real=True)
    shape=s.sin(5*tau)
    side=s.exp(-2*s.I*tau)
    period=2*s.pi
    for f in [shape,side]:
        need(s.simplify(f.subs(tau,tau+period)-f)==0,"locked period")
    phase=c*tau+a*shape
    jump=s.simplify(phase.subs(tau,tau+period)-phase)
    need(s.simplify(jump/period-c)==0,"lift mean")
    pulse=s.cos(5*tau)
    need(s.integrate(pulse,(tau,0,period))==0,"instantaneous control")
    weights=[6]*7+[-7]*6
    sine=[0]*4+[1]*3+[0]*3+[1]*3
    u=sum(i*j for i,j in zip(weights,sine))
    need(s.sin(s.pi*u/2)==1 and sum(weights)==0,"trace phase")
    return dict(response_identity=True,inverse_slope=str(speed.diff(z).subs(z,0)),
                toy_windings=[5,2],toy_mean=str(s.simplify(jump/period)),
                instantaneous_control_mean=0,shifted_trace_sine=1,
                scope="Conditional identities only. No EXCH existence or frequency enclosures.")


if __name__=="__main__":
    print(json.dumps(check(),indent=2,sort_keys=True))
