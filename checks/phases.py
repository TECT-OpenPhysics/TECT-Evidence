"""An eight-phase classical control. No external files or measurement data."""
import json
import itertools
from sympy import Rational, cos, pi, sign, simplify, sqrt


def need(ok, name):
    if not ok:
        raise ArithmeticError(name)


def run():
    phases = [(2*k+1)*pi/8 for k in range(8)]
    angles = [0, pi/2, pi/4, -pi/4]
    table = [[cos(p-x).expand(trig=True) for x in angles] for p in phases]
    count = len(table)
    signs = [[int(sign(x)) for x in row] for row in table]
    need(all(i in (-1, 1) for row in signs for i in row), "no ties")
    for col in zip(*table):
        need(simplify(sum(col)) == 0, "zero mean")
        need(simplify(sum(x*x for x in col)/count) == Rational(1, 2), "second moment")
    need(all(sum(c) == 0 for c in zip(*signs)), "balanced signs")
    pairs = list(itertools.product((0, 1), (2, 3)))

    def products(rows):
        return [simplify(sum(v[i]*v[j] for v in rows)*Rational(1, count))
                for i, j in pairs]

    def score(e):
        return simplify(sum(e[:3])-e[3])

    raw = products(table)
    binary = products(signs)
    pearson = [2*x for x in raw]
    need(all(simplify(v-cos(angles[i]-angles[j])/2) == 0
             for (i,j),v in zip(pairs,raw)), "cosine")
    need(score(raw) == sqrt(2) and score(binary) == 2, "bounded scores")
    need(score(pearson) == 2*sqrt(2), "standardization")
    need(simplify(2*table[0][0]**2-1).is_positive, "unit bound lost")
    corners = {a*b+a*d+c*b-c*d for a,c,b,d in itertools.product((-1,1), repeat=4)}
    need(corners == {-2,2}, "corner bound")
    return dict(samples=count, order=["00","01","10","11"], profiles=signs,
                raw=list(map(str,raw)), binary=list(map(str,binary)),
                raw_score=str(score(raw)), binary_score=str(score(binary)),
                standardized_score=str(score(pearson)), corner_scores=sorted(corners),
                scope="One common phase table. Standardized amplitudes exceed one.")


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
