"""Two positively weighted laws on the very same four Fourier inputs."""
from fractions import Fraction as F
from itertools import product
from math import comb
import json


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def input_data(c, d):
    # Unnormalized coefficients. Use real signs for preparation only.
    modes = {}
    for j in range(4):
        k = 3 + j
        modes[k] = c * comb(3, j)
        modes[-k] = d * (-1)**k * comb(3, j)
    density = {}
    for i, a in modes.items():
        for j, b in modes.items():
            density[i-j] = density.get(i-j, 0) + a*b
    m = sum(comb(3, j) for j in range(4))
    power = sum(comb(3, j)**2 for j in range(4))
    x = F(sum(modes.values()), m)
    y = F(sum(a * (-1)**abs(k) for k, a in modes.items()), m)
    require((x, y) == (c, d), "fixed center rule")
    return (x, y), (F(density[0], power),
                    F(sum(a*a for a in density.values()), power**2))


def run():
    rows = [input_data(c, d) for c, d in product((1, -1), repeat=2)]
    moments = {item[1] for item in rows}
    require(moments == {(2, F(241, 50))}, "matched moments")
    points = [item[0] for item in rows]
    tables = []
    for rho in (F(1, 2), F(-1, 2), F(0)):
        # Four prior weights set on the sign labels before any reading.
        weights = [(1+rho*c*d)/4 for c, d in product((1, -1), repeat=2)]
        require(min(weights) > 0 and sum(weights) == 1, "support")
        for i in (0, 1):
            for v in (1, -1):
                require(sum(p for xy, p in zip(points, weights)
                            if xy[i] == v) == F(1, 2), "fair marginal")
        score = sum(x*y*p for (x, y), p in zip(points, weights))
        require(score == rho, "product mean")
        tables.append(dict(weights=list(map(str, weights)), raw=str(score)))
    return dict(order=[[int(x), int(y)] for x, y in points],
                moments=list(map(str, next(iter(moments)))), laws=tables,
                scope="Four preparations at fixed readout. No invariant measure or experimental claim.")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
