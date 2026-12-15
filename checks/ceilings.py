"""Two sharp CHSH ceilings. The second protocol has a cross input."""
from fractions import Fraction as F
from itertools import product
import json


PAIRS = list(product((0, 1), repeat=2))


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def bit(a):
    return 1 if a >= 0 else -1


def score(table):
    return sum((-1)**(x*y)*table[x,y][0]*table[x,y][1] for x,y in PAIRS)


def coupled(target, source, response):
    # The first wing receives a small term depending on the other setting.
    u = F(7*target, 10)
    quadrature = [u + F(1,10), u - F(1,10)]
    out = {}
    for x,y in PAIRS:
        a = source * (response * (quadrature[y]-u) if x==0 else 1)
        b = source * (quadrature[1] if y==0 else -quadrature[0])
        check(a and b, "strict signs")
        out[x,y] = (bit(a),bit(b))
    return out


def run():
    local = [score({(x,y):(w[x],w[y+2]) for x,y in PAIRS})
             for w in product((-1,1),repeat=4)]
    check(set(local)=={-2,2}, "local ceiling")
    h = F(1,100)
    rows = []
    for j in (1,-1):
        tables = [coupled(j,s,h) for s in (1,-1)]
        for x,y in PAIRS:
            a,b = tables[0][x,y]
            check(a*b==j*(-1)**(x*y) and tables[1][x,y]==(-a,-b), "fair signs")
            # A classical simulator can use y at A.
            check(a==(-1)**((1-x)*y) and b==j*(-1)**y, "one-bit control")
        check(all(score(t)==4*j for t in tables), "attainment")
        rows.append(dict(target=j,first_atom=[list(tables[0][xy]) for xy in PAIRS],
                         score=score(tables[0])))
    return dict(order=["00","01","10","11"], local_extrema=[min(local),max(local)],
                local_assignments=len(local), margin=str(h/10), coupled=rows,
                scope="Ideal threshold example with a remote input. No isolated Bell experiment.")


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
