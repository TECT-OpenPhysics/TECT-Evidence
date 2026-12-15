"""EV-ST-023. Rational checks for the event bound and its limitations."""
from fractions import Fraction as Q
from math import prod
import json


def need(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def run():
    K = 3
    d = 2*K + 2*K
    # Floor change m requires at least 2*m-1 real-axis hits.
    cap = max(m for m in range(2*d+1) if 2*m-1 <= 2*d)
    even = max(m for m in range(2*d+1) if 2*m-1 <= d//2)
    # Sharpness for general signals only. s=tan(x/2), right end sqrt(2)-1.
    # Divide by positive cos(x/2)^(2d). Remaining signal t*prod(a_j-t-s).
    lo, hi = Q(2,5), Q(21,50)
    need((1+lo)**2 < 2 < (1+hi)**2, "endpoint")
    a = [1+Q(i+1,100) for i in range(2*d)]
    T = Q(9,10)
    need(0 < hi < min(a) and max(a)-lo < T < min(a), "all cuts")
    need(len(set(a)) == 2*d, "simple roots")
    # On t+s=a_j the partial derivatives agree, after positive scaling.
    # Each positive derivative contributes one forward turn to the top cut.
    derivatives = [-prod(b-z for b in a if b != z) for z in a]
    need(all(derivatives), "no defects")
    top = sum(v > 0 for v in derivatives)
    edges = [sum(0 < z-s <= T and v > 0 for z,v in zip(a,derivatives))
             for s in [0,lo,hi]]
    need(edges[1] == edges[2] and edges[1]-edges[0] == top == cap, "saturated bound")
    # Two fold tests. F=(t-1)^2 + p*(sin(x)/sin(pi/4)-1/2), 0<=t<=2.
    # Horizontal cuts positive. The upward root is 1+sqrt(-constant).
    folds = []
    for p in (-1,1):
        constants = [p*(s-Q(1,2)) for s in (0,1)]
        need(all(0 < abs(v) < 1 for v in constants), "regular boundary")
        counts = [int(c < 0) for c in constants]
        det = -2*p
        degree = 1 if det > 0 else -1
        need(counts[1]-counts[0] == degree, "degree sign")
        folds.append(degree)
    # Strongest-line test alone fails. sin(t)+b*sin(2t) has an extra
    # upward crossing at pi when b>1/2. Extra off-axis roots slope downward.
    ticks = []
    for b in (Q(0),Q(3,4)):
        need(0 <= b < 1 and 2*b != 1, "strongest line and simple events")
        extra = int(2*b > 1)
        if extra:
            cosine = -1/(2*b)
            need(abs(cosine) < 1 and -2*b*(1-cosine**2) < 0, "other roots")
        ticks.append(1+extra)
    need(ticks == [1,2], "mismatch")
    # Conditional perturbed-clock envelope in units of the main amplitude.
    leak = (Q(".02")*Q(".80")+2*Q(".0000015")*Q("1.70")/Q(".40"))/Q(".175")
    width, error = Q(".1"), Q(".095")
    need(leak < Q(".092") < error < width-width**3/6, "sign margin")
    need(1-width**2/2-error > Q(".89"), "slope margin")
    lag = 2*width/Q(".40")
    need(lag == Q(1,2), "arrival ceiling")
    return dict(spatial_degree=d, two_cut_bound=2*cap, synchronized_strip_bound=cap,
                even_cosine_strip_bound=even, sharp_example=top, fold_indices=folds,
                same_largest_line_events=ticks, conditional_lag_below=str(lag),
                scope="Signal identities and error inequalities only. Examples are not EXCH trajectories.")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
