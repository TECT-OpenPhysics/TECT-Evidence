"""EV-MA-006. Conditional exact arithmetic on outward spectral inputs."""
from fractions import Fraction as F
import json

# K, bare high diagonal, diagonal gain and imbalance, single-axis gain and imbalance.
# The last two transverse blocks are related by coordinate interchange.
INPUTS = [
    [6,["0.38915969034928","0.38915969034929"],["0.01427359396023","0.01427359396024"],["0.9999561276008","0.9999561276009"],["0.01496108003332","0.01496108003333"],["0.9996090134034","0.9996090134035"]],
    [7,["0.38916053027606","0.38916053027607"],["0.01427306465417","0.01427306465418"],["0.9999561238391","0.9999561238392"],["0.01496061283381","0.01496061283382"],["0.9996090013633","0.9996090013634"]],
    [8,["0.38916053027606","0.38916053027607"],["0.01427306465417","0.01427306465418"],["0.9999561238391","0.9999561238392"],["0.01496061283381","0.01496061283382"],["0.9996090013633","0.9996090013634"]],
    [9,["0.38916053036108","0.38916053036109"],["0.01427306466845","0.01427306466846"],["0.9999561238393","0.9999561238394"],["0.01496061284521","0.01496061284522"],["0.9996090013681","0.9996090013682"]],
    [10,["0.38916053036108","0.38916053036109"],["0.01427306466845","0.01427306466846"],["0.9999561238393","0.9999561238394"],["0.01496061284521","0.01496061284522"],["0.9996090013681","0.9996090013682"]],
    [11,["0.38916053036306","0.38916053036307"],["0.01427306466626","0.01427306466627"],["0.9999561238393","0.9999561238394"],["0.01496061284342","0.01496061284343"],["0.9996090013680","0.9996090013681"]],
    [12,["0.38916053036306","0.38916053036307"],["0.01427306466626","0.01427306466627"],["0.9999561238393","0.9999561238394"],["0.01496061284342","0.01496061284343"],["0.9996090013680","0.9996090013681"]],
    [13,["0.38916053036306","0.38916053036307"],["0.01427306466625","0.01427306466626"],["0.9999561238393","0.9999561238394"],["0.01496061284341","0.01496061284342"],["0.9996090013680","0.9996090013681"]],
    [14,["0.38916053036306","0.38916053036307"],["0.01427306466625","0.01427306466626"],["0.9999561238393","0.9999561238394"],["0.01496061284341","0.01496061284342"],["0.9996090013680","0.9996090013681"]],
    [15,["0.38916053036306","0.38916053036307"],["0.01427306466625","0.01427306466626"],["0.9999561238393","0.9999561238394"],["0.01496061284341","0.01496061284342"],["0.9996090013680","0.9996090013681"]],
]

def need(value, message):
    if not value:
        raise ArithmeticError(message)


def enclose(lo, hi):
    scale = 10**10
    def fixed(number):
        a,b = divmod(abs(number), scale)
        return ("-" if number<0 else "")+str(a)+"."+str(b).zfill(10)
    return [fixed(lo*scale//1), fixed(-((-hi*scale)//1))]


def check():
    result = []
    previous = None
    for k, *columns in INPUTS:
        need(k==len(result)+6, "integer scan")
        h, g1, s1, g, s = [tuple(map(F,pair)) for pair in columns]
        need(all(0 < a <= b for a,b in [h,g1,s1,g,s]) and max(s1+s)<1, "input signs")
        L = 2*k-2
        diagonal = [2*h[i]*s1[i]/(L*g1[1-i]) for i in (0,1)]
        cost = [h[i]*s[i]/L for i in (0,1)]
        ratio = [cost[i]/g[1-i] for i in (0,1)]
        taylor = [(cost[i]-g[1-i])/2 for i in (0,1)]
        need(ratio[1]<diagonal[0], "optimizer")
        need(previous is None or previous>ratio[1], "unresolved step")
        previous=ratio[0]
        need(min(diagonal[0],2*ratio[0])>1, "no-sharing control")
        need((k<=14 and ratio[0]>1 and taylor[0]>0) or
             (k==15 and ratio[1]<1 and taylor[1]<0), "crossing")
        # Unit low norm, half on each axis. Either corner or two separate modes.
        for b in s:
            for x,y,z in [(b/L,0,0),(0,b/L,b/L)]:
                need(L*(x+y)==b and L*(x+z)==b,"two constraints")
        result.append(dict(K=k, ratio=enclose(*ratio), diagonal=enclose(*diagonal),
                           net_mean_Taylor=enclose(*taylor)))
    need(len(result)==10, "complete scan")
    return result


if __name__=="__main__":
    print(json.dumps(check(), indent=2, sort_keys=True))
