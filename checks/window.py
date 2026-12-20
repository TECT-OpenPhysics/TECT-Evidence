"""Conditional arithmetic for two signed energy integrals and rising ticks."""
from fractions import Fraction as Q
import json


def check(ok,label):
    if not ok:
        raise ArithmeticError(label)


def main():
    # Inputs are outward bounds for leading responses, not full trajectories.
    # Each integer is a lower endpoint in millionths. Upper endpoint adds one.
    samples = [[826693,884160,893747],[797149,860707,936575],
               [683200,711449,857776]]
    scale = 10**6
    rem = Q(1,10**7)
    family = []
    for row in samples:
        a,b,c = [Q(n,scale) for n in row]
        # Bernstein numerator and denominator controls in x=2b on [0,1].
        top = [a+Q(1,scale), Q(9,4)*(b+Q(1,scale))-a/2-3*c/4,
               Q(3,2)*(c+Q(1,scale))]
        upper = max(x/y for x,y in zip(top,[1,1,Q(3,2)]))+rem
        check(upper<Q('.94'),'continuous shape range')
        family.append(str(upper))
    # A C^2 leading response is no farther from its chords than M h^2 / 8.
    allowance = 2*Q('1.53')*Q('.001')**2/8+rem
    check(Q('.99003')-allowance>Q('.99') and Q('.46')-allowance>Q('.45'),'floor')
    check(Q('1.00999')+allowance<Q('1.01'),'ceiling')
    check(Q('.989946')+rem<Q('.99') and Q('1.010051')-rem>Q('1.01'),'exits')
    # One local signal r Im(exp(i omega t) z) with real positive z(0).
    wlo,whi = Q('.387259665'),Q('.387259666')
    E,H = 13*Q(1,10**18),3*Q(1,10**17)
    radius = Q('.24')
    check(E<radius/2 and wlo*(radius-E)-H>Q('.09'),'strict crossing')
    dt = 2*E/(radius*wlo)
    check(dt<Q(3,10**16),'phase error')
    lo,hi = 2*Q('3.1415926')/whi,2*Q('3.1415927')/wlo
    check(10*hi+dt<163<11*lo-dt and lo-dt>7,'event count')
    return dict(inputs_millionths=samples,upper_by_spacing=family,
                primary_exit_milli=[3367,3368],absolute_exit_milli=[299,300],
                interpolation_and_flow=str(allowance),tick_bound=str(dt),
                complete_returns=10,returns_meeting_all_primary_requirements=0,
                scope='Conditional arithmetic. Response inputs are assumed.')


if __name__=="__main__":
    print(json.dumps(main(),sort_keys=True,indent=2))
