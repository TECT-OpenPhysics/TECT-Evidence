"""Degree-84 test by forced waves, vector transport and backward moments.

No previous calculation is loaded. Integer arithmetic throughout. The two
comparison inputs at the end belong to the already published test.
"""
from collections import defaultdict
from itertools import combinations_with_replacement as unordered, product
from math import isqrt
import json
import numpy as np

# A slot is a zero-based mode number in concatenated path order.
LEFT, RIGHT = range(7), range(7, 13)
PAIRS = ((0, 6), (1, 5), (2, 4), (3, 3), (7, 12), (8, 11), (9, 10))
BOX = (6, 6, 6, 3, 7, 7, 7)
N = len(BOX)
END = sum(BOX[:4])
assert END == sum(BOX[4:])
SLOTS = range(13)
AXES = range(N)
ZERO = (0,) * N


class Collision(Exception):
    """An inverse needed over the number field is unavailable here."""


def prime(p):
    return p > 2 and all(p % i for i in range(2, isqrt(p) + 1))


def valid(z, p):
    return pow(z, 112, p) == 1 and all(pow(z, k, p) != 1 for k in (56, 16))


def basis(p, z):
    """Build sine modes by the nearest-neighbor recurrence, unit norm.
    Obtain the second weight and the momentum by site inner products.
    """
    assert prime(p) and valid(z, p)
    fast, slow, modes = [], [], []
    kick = [[0] * 13 for _ in SLOTS]
    for block, sign in ((LEFT, 1), (RIGHT, -1)):
        n = len(block)
        sites = [sign * k for k in range(1 - n, n, 2)]
        root = pow(z, 56 // (n + 1), p)
        # Fix a common normalization within each path.
        scale = next(r for r in range(p) if ((n+1)*r*r-2) % p == 0)
        for j in range(1, n + 1):
            t = pow(root, j, p)
            lam = (t + pow(t, -1, p)) % p
            line = [0, scale * (t - pow(t, -1, p)) * pow(2*pow(z, 28, p), -1, p) % p]
            for _ in range(n):
                line.append((lam * line[-1] - line[-2]) % p)
            assert line.pop() == 0
            modes.append(dict(zip(sites, line[1:], strict=True)))
            fast.append(sign * lam % p)
            slow.append(2 * sign * sum(x*y for x, y in zip(line[1:], line[3:])) % p)
        for i, j in product(block, repeat=2):
            vals = [modes[i][s]*modes[j][s] for s in sites]
            assert sum(vals) % p == int(i == j)
            kick[i][j] = sum(s*c for s, c in zip(sites, vals)) % p
        assert sum(slow[i] for i in block) % p == 0
    assert all(kick[i][i] == 0 for i in SLOTS)
    for i, j in PAIRS:
        assert (fast[i] + fast[j]) % p == 0 and slow[i] == slow[j]
    return fast, [2 * slow[i] % p for i, j in PAIRS], modes, kick


def extract(wave):
    """Zero fast harmonic using integer balances. Slots repeat."""
    counts = [wave.count(i) for i in SLOTS]
    if any(counts[i] != counts[j] for i, j in PAIRS):
        return None
    assert not counts[3] % 2
    return tuple(counts[i] // (1 + (i == j)) for i, j in PAIRS)


def average(left, right, p):
    out = defaultdict(int)
    for a, b in product(left, right):
        pair = extract(a + b)
        if pair is not None:
            out[pair] += left[a] * right[b]
    return {a: v % p for a, v in out.items() if v % p}


def sources(p, z):
    fast, slow, modes, kick = basis(p, z)
    # Site correlations of the elementary even-odd waves.
    waves = {}
    for i, j in product(LEFT, RIGHT):
        d = defaultdict(int)
        for h, k in product(modes[i], modes[j]):
            d[h + k] += modes[i][h] * modes[j][k]
        waves[i, j] = {h: x % p for h, x in d.items()}
    # Direct dual forcing -2 D*(1-4 projection) times the other block.
    forcing = [defaultdict(int) for _ in SLOTS]
    for (i, j), (k, l) in product(waves, repeat=2):
        c = -2*sum((1-4*(abs(h) <= 6))*y*waves[k, l][-h]
                   for h, y in waves[i, j].items())
        forcing[k][tuple(sorted((i, j, l)))] += c
        forcing[l][tuple(sorted((i, j, k)))] += c
    W = defaultdict(int)
    tests = paired = 0
    for a, b in product(unordered(LEFT, 2), unordered(RIGHT, 2)):
        idx = a + b
        delta = sum(fast[i] for i in idx) % p
        tests += 1
        neutral = extract(idx) is not None
        if not delta and not neutral:
            raise Collision('quartic')
        assert not (neutral and delta)
        paired += neutral
        # Each distinct output slot sees its own cubic input.
        for i in set(idx):
            r = list(idx)
            r.remove(i)
            f = forcing[i][tuple(r)] % p
            if neutral:
                assert not f
                continue
            response = f * pow(delta, -1, p) % p
            for j in SLOTS:
                if kick[i][j]:
                    W[tuple(sorted(r + [j]))] += response * kick[i][j]
    assert all(forcing)
    assert tests == len(list(unordered(LEFT, 2)))*len(list(unordered(RIGHT, 2)))
    assert paired == 4*3
    W = {a: v % p for a, v in W.items() if v % p}
    V = {a: -v % p for a, v in average(W, {(): 1}, p).items()}
    F = {a: v*pow(2, -1, p) % p for a, v in average(W, W, p).items()}
    # Project velocities of the seven products, before introducing momenta.
    flow = []
    for a, b in PAIRS:
        D = defaultdict(int)
        for i, j in ((a, b), (b, a)):
            for k in SLOTS:
                if kick[i][k]:
                    D[tuple(sorted((k, j)))] += kick[i][k]
        assert not average(D, {(): 1}, p)
        assert not average(D, W, p)
        flow.append(D)
    metric = {}
    for i, j in product(AXES, repeat=2):
        for c, v in average(flow[i], flow[j], p).items():
            shift = tuple(c[s] - (s == i) - (s == j) for s in AXES)
            if shift != ZERO:
                assert i == j and shift[i] == -1 and shift.count(1) == 1
            metric[i, j, shift] = v
    assert all(metric[j, i, s] == v for (i, j, s), v in metric.items())
    assert all(sum(a[:4]) == sum(a[4:]) == 2 for a in F)
    assert all(sum(a[:4]) == sum(a[4:]) == 1 for a in V)
    return slow, V, F, metric, [tests, paired, len(W), len(V), len(F), len(metric)]

def partitions(bounds):
    parts = [[] for _ in range(END + 1)]
    for a in product(*(range(u+1) for u in bounds)):
        parts[sum(a)].append(a)
    return parts


# Global arrays of exponents and consecutive positions within layers.
A, B = partitions(BOX[:4]), partitions(BOX[4:])
cells = [list(product(l, r)) for l, r in zip(A, B)]
labels = [a+b for layer in cells for a, b in layer]
index = {a: j for j, a in enumerate(labels)}
powers = np.array(labels, dtype=np.int64)
count = len(labels)
level = [x for x in np.split(np.arange(count), np.cumsum(list(map(len, cells)))[:-1])]
sizes = [len(L) for L in level]
assert len(index) == count and labels[-1] == BOX and sizes[-1] == 1


def parts(rows, i, j):
    pos = {a: t for t, a in enumerate(rows[i+j])}
    return np.array([(r, s, pos[d]) for r, a in enumerate(rows[i])
                     for s, b in enumerate(rows[j])
                     if (d := tuple(x+y for x, y in zip(a, b))) in pos],
                    dtype=np.int64)


def edges(i, j, backward=False):
    # All a+b=c in the box. Sort by output for each integer reduction.
    L, R = parts(A, i, j), parts(B, i, j)
    stride = np.array([len(B[t]) for t in (i, j, i+j)])
    offset = np.array([level[t][0] for t in (i, j, i+j)])
    for start in range(0, len(L), max(1, 75000 // len(R))):
        sub = L[start:start+max(1, 75000 // len(R))]
        links = (sub[:, None, :]*stride + R + offset).reshape(-1, 3)
        arr = links[np.argsort(links[:, 1 if backward else 2])].T.copy()
        to = arr[1 if backward else 2]
        cut = np.r_[0, 1 + np.flatnonzero(to[:-1] != to[1:])]
        assert max(np.diff(np.r_[cut, len(to)])) <= max(sizes)
        yield (*arr, to[cut], cut)


def transport(p, z):
    weights, sensor, potential, metric, audit = sources(p, z)
    # Dot products reduced before the third factor. Each output sum for a
    # layer is bounded by the maximum row count times a small dot product.
    assert p < 100000 and N <= 7 and max(BOX) <= 7
    assert (2*N+1) * max(sizes) * p**2 < 2**63
    assert sum(BOX)*p**2 < 2**63
    rates = (powers @ np.array(weights, dtype=np.int64)) % p
    if np.any(rates[1:-1] == 0):
        raise Collision('proper weight')
    assert rates[-1] == rates[0] == 0
    inv = np.array([0]+[pow(int(x), -1, p) for x in rates[1:-1]]+[0], dtype=np.int64)
    # Coefficients of momenta conjugate to the seven logarithmic coordinates.
    T = np.zeros((count, N), dtype=np.int64)
    U = np.zeros_like(T)
    fixed = np.zeros((N, N), dtype=np.int64)
    kicks = {}
    for (i, j, s), y in metric.items():
        if s == ZERO:
            fixed[i, j] = y
        else:
            kicks[i, s.index(1)] = y
    moved = {key: np.zeros(count, dtype=np.int64) for key in kicks}
    forward, backward = [], []
    half = (p+1)//2
    for a, y in potential.items():
        T[index[a]] = y * powers[index[a]] % p
    for k in range(2, END, 2):
        w = level[k]
        visits = 0
        for i in range(2, k, 2):
            for a, b, c, dest, cut in edges(i, k-i):
                visits += len(a)
                # Advect the vector graph. Compute explicit log forces
                # only for terms which transfer a product to a new axis.
                speed = (powers[b] * U[a]).sum(axis=1) % p
                force = T[b] * speed[:, None]
                for (s, t), shifted in moved.items():
                    pair = shifted[a] * T[b, s]
                    # shifted stores half of this channel.
                    force[:, s] -= pair
                    force[:, t] += pair
                T[dest] = (T[dest] + np.add.reduceat(force, cut, axis=0)) % p
        T[w] = (-T[w] * inv[w, None]) % p
        assert not np.any(T[w][powers[w] == 0])
        # Independent diagnostic only. No scalar potential is used in solving.
        dual = (T[w].sum(axis=1) * pow(2*k, -1, p)) % p
        assert np.all((T[w]-powers[w]*dual[:, None]) % p == 0)
        # Independent side phase and balanced action.
        assert np.all((T[w, :4].sum(axis=1)-T[w, 4:].sum(axis=1)) % p == 0)
        U[w] = T[w] @ fixed.T % p
        for (s, t), y in kicks.items():
            mask = (powers[w, s] > 0) & (powers[w, t] < BOX[t])
            src = w[mask]
            delta = np.eye(N, dtype=np.int64)[t] - np.eye(N, dtype=np.int64)[s]
            dst = np.array([index[tuple(v)] for v in powers[src]+delta], dtype=np.int64)
            h = (T[src, s] * y) % p
            moved[s, t][dst] = h * half % p
            U[dst, s] = (U[dst, s] + h) % p
        forward.append([k, len(w), visits, int(T[w].sum() % p), int(U[w].sum() % p)])
    # A left invariant linear functional. It integrates a test polynomial
    # without ever solving a scalar equation for its time primitive.
    avg = np.zeros(count, dtype=np.int64)
    avg[-1] = 1
    for j in range(END-2, 0, -2):
        visits = 0
        for i in range(2, END-j+1, 2):
            for a, b, c, dest, cut in edges(i, j, True):
                visits += len(a)
                speed = (powers[b] * U[a]).sum(axis=1) % p
                avg[dest] = (avg[dest] + np.add.reduceat(speed * avg[c], cut)) % p
        w = level[j]
        avg[w] = (-avg[w] * inv[w]) % p
        backward.append([j, len(w), visits, int(np.count_nonzero(avg[w])), int(avg[w].sum() % p)])
    terms = [int(y * avg[index[a]] % p) for a, y in sorted(sensor.items())]
    return dict(p=p, root=z, sources=audit, forward=forward, backward=backward,
                contributions=terms, value=sum(terms) % p)


def run():
    rejected = []
    for p in range(60001, 100000):
        if p % 112 != 1 or not prime(p):
            continue
        z = next(r for r in range(2, p) if valid(r, p))
        try:
            new = transport(p, z)
        except Collision as issue:
            rejected.append([p, z, str(issue)])
            continue
        break
    else:
        raise ValueError('No admissible specialization in range')
    # Comparison input and oracle from the published degree-84 example.
    reference = transport(50513, 13547)
    assert reference['value'] == 21159 and new['value'] != 0
    # Negative control: a split prime can still be inadmissible.
    bad = 50177
    trial = next(r for r in range(2, bad) if valid(r, bad))
    try:
        transport(bad, trial)
    except Collision as exc:
        control = [bad, trial, str(exc)]
    else:
        raise ArithmeticError('Missed control collision')
    return dict(rejected=rejected, fields=[new, reference], control=control)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    print(json.dumps(run(), indent=2))
