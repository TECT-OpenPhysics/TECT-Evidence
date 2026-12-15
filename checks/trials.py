"""CHSH audit. Complete trials, retained coincidences and biased sources."""
from fractions import Fraction as F
from itertools import product
import json


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def responses(label, x, y):
    i, j, sign = label
    c = sign * (-1j)**i
    d = sign * (-1)**(i*j) * (-1j)**j
    # The complex factors are signed coordinate units, represented exactly.
    a = int((1j**x * c).real)
    b = int((1j**y * d).real)
    check(a == sign * (x == i) and b == sign*(-1)**(i*j)*(y == j), "local rules")
    return a, b


def run():
    pairs = list(product((0, 1), repeat=2))
    labels = list(product((0, 1), (0, 1), (1, -1)))
    rows = []
    for x, y in pairs:
        outputs = [responses(z, x, y) for z in labels]
        hits = [(a,b) for a,b in outputs if a and b]
        check(sum(bool(a) for a,b in outputs) == sum(bool(b) for a,b in outputs)
              == 4 and len(hits)==2, "detection rates")
        check(all(sum(col)==0 for col in zip(*hits)), "fair retained signs")
        all_mean = F(sum(a*b for a,b in outputs), len(outputs))
        kept_mean = F(sum(a*b for a,b in hits), len(hits))
        # Half uniform and half targeted before the trial. No filtering here.
        weights = [F(1,2*len(labels)) + F(int((i,j)==(x,y)),4)
                   for i,j,s in labels]
        check(sum(weights)==1 and min(weights)>0, "positive conditional law")
        biased = sum(p*a*b for p,(a,b) in zip(weights,outputs))
        check(kept_mean == (-1)**(x*y) and 4*all_mean == kept_mean, "signed pair")
        rows.append((all_mean, kept_mean, biased))
    scores = [sum((-1)**(x*y)*v for (x,y),v in zip(pairs,col)) for col in zip(*rows)]
    check(scores == [1,4,F(5,2)], "audit scores")
    return dict(order=["00","01","10","11"], columns=["complete","coincidences","biased"],
                products=[list(map(str,row)) for row in rows], scores=list(map(str,scores)),
                labels=len(labels), single_rate="1/2", coincidence_rate="1/4",
                scope="Only the complete column uses one common input law and all trials. No Bell violation.")


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
