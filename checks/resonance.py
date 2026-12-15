"""EV-ST-018. Integer and Fourier controls for a conditional return argument."""
from fractions import Fraction as Q
from math import gcd
import json
import sympy as s


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def balanced(block, target):
    # Floor the shifted entries and round up the largest remainders.
    need_sum = target * len(block)
    shift = Q(target) - sum(block) / len(block)
    y = [x + shift for x in block]
    z = [int(x // 1) for x in y]
    indices = sorted(range(len(z)), key=lambda i: y[i] - z[i], reverse=True)
    left = need_sum - sum(z)
    require(0 <= left < len(z), "integer deficit")
    for i in indices[:left]:
        z[i] += 1
    require(sum(z) == need_sum and max(abs(x-t) for x,t in zip(y,z)) < 1,
            "sum-preserving rounding")
    return z


def winding(x):
    a, b = x[-13:-6], x[-6:]
    mean = sum(a)/7
    require(6*sum(a) == 7*sum(b), "off the trace plane")
    m = round(mean)
    k = [round(t) for t in x[:-13]] + balanced(a,m) + balanced(b,m)
    require(6*sum(k[-13:-6]) == 7*sum(k[-6:]), "winding relation")
    require(max(abs(t-u) for t,u in zip(x,k)) <= Q(3,2), "rounding bound")
    return k


def check():
    l = [6]*7 + [-7]*6
    sine = [0]*4 + [1]*3 + [0]*3 + [1]*3
    parity = [0]*7 + [1]*6
    dot = lambda x,y: sum(a*b for a,b in zip(x,y))
    require(gcd(*l)==1 and sum(l)==0 and dot(l,parity)%2==0, "phase")
    flips = dot(l,sine)
    require(flips%2==1, "reflection")
    # The block means coincide, componentwise nearest rounding loses the relation.
    x = [Q(21,2)+i+Q(i,7) for i in range(-3,4)]
    x += [Q(21,2)+i+Q(i,13) for i in (-5,-3,-1,1,3,5)]
    raw = dot(l,[round(t) for t in x])
    require(raw!=0, "naive control")
    k = winding(x)
    require(dot(l,k)==0 and min(k)>0 and len(set(k))>1, "balanced control")
    try:
        winding([x[0]+1]+x[1:])
    except ArithmeticError as exc:
        require(str(exc)=="off the trace plane", "wrong rejection")
    else:
        raise ArithmeticError("accepted a displaced target")

    t, delta, c, inertia, u, v = s.symbols("t delta c inertia u v", real=True, nonzero=True)
    speed = 2*c*u*v*s.sin(delta*t)/inertia
    displacement = -2*c*u*v*(s.cos(delta*t)-1)/(inertia*delta)
    require(s.simplify(displacement.diff(t)-speed)==0, "primitive sign")
    require(s.simplify(speed.subs(t,-t)+speed)==0, "odd speed")
    require(s.simplify(displacement.subs(t,2*s.pi/delta))==0, "return")
    # Resonance alone allows a nonzero mean for an abstract odd observable.
    phase = s.pi/(2*l[0])
    counter = s.sin(dot(l,k)*t + l[0]*phase)
    require(counter==1, "phase counterexample")
    power = s.degree(s.Symbol("r")**7 * s.Symbol("r")**(-2))
    require(power==5, "window")
    return dict(trace_length=sum(map(abs,l)), reflection_weight=flips,
                naive_trace=raw, balanced_trace=dot(l,k), toy_winding=k,
                off_plane_rejected=True, displacement_after_cycle=0,
                shifted_toy_mean=int(counter), residual_power=int(power),
                scope="Arithmetic and symbolic controls only. The shifted example is an abstract observable.")


if __name__=="__main__":
    print(json.dumps(check(),indent=2,sort_keys=True))
