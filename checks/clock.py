"""EV-ST-010. Python 3.12 standard library. Pass the folder of Zheng et al. CSVs."""
import argparse
import csv
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from hashlib import md5
import io
import itertools
import json
from pathlib import Path

getcontext().prec = 52
# External inputs: Zheng et al., DOI 10.1038/s41467-023-40629-8, Methods
# (10), Table 1 and DOI 10.5281/zenodo.8184043 v1. Exact SI speed.
C = 299792458
G = D("-9.803")
SYSTEMATIC = D("2.5")
PANEL_SHIFTS = [D(x) for x in ("-15.7", "-11.8", "-95.3")]
PANEL_ERRORS = [D(x) for x in ("1.5", "1.2", "1", "1", ".5", ".1", ".5")]
DIGESTS = ["a829e2044f0ef2dd450435d7b790e8c7", "8edb5d957e81a07b07e9d350afe43e3a",
           "257eab6f29cf3480c536cac73ed3998a", "53987b91b94d75d844f865ac0a778e75"]


def require(ok, label):
    if not ok:
        raise ValueError(label)


def source(folder, i):
    blob = (folder / f"Fig{i}.csv").read_bytes()
    require(md5(blob, usedforsecurity=False).hexdigest() == DIGESTS[i-1], f"Fig{i} source")
    return list(csv.reader(io.StringIO(blob.decode("utf8"))))


def mean(y, s):
    require(len(y) == len(s) > 1 and min(s) > 0, "uncertainties")
    w = [1 / e**2 for e in s]
    total = sum(w)
    m = sum(a*b for a, b in zip(w, y)) / total
    chi = sum(a*(b-m)**2 for a, b in zip(w, y)) / (len(w)-1)
    return m, (1/total).sqrt(), chi


def regress(x, y, s, free):
    require(len(x) == len(y) == len(s) and min(s) > 0, "fit dimensions")
    w = [1/e**2 for e in s]
    center = sum(a*b for a, b in zip(w, x))/sum(w) if free else D(0)
    norm = sum(a*(b-center)**2 for a, b in zip(w, x))
    return (sum(a*(b-center)*c for a, b, c in zip(w, x, y))/norm, (1/norm).sqrt())


def fit_panel(rows, start, width, scale):
    points = [[D(r[j]) for j in range(start, start+width)] for r in rows if r[start]]
    x, y, u = ([p[j] for p in points] for j in (0, -2, -1))
    def fit(z, free):
        return [a*scale for a in regress(z, y, u, free)]
    out = dict(rows=len(points), free=fit(x, True), origin=fit(x, False))
    if start == 0 and width == 4:
        slopes = [fit([t[0]+sign*t[1] for t, sign in zip(points, signs)], True)[0]
                  for signs in itertools.product((-1, 1), repeat=len(points))]
        out["horizontal_error_corners"] = [min(slopes), max(slopes)]
    return out


def benchmark():
    reference = G*D("0.01")/C**2*D("1e19")
    require(round(reference, 1) == D("-10.9"), "reference oracle")
    require(-reference == -G*D("1e17")/C**2, "reverse order and SI units")
    correction = -sum(PANEL_SHIFTS)
    rss = sum(x*x for x in PANEL_ERRORS).sqrt()
    require(round(rss, 1) == SYSTEMATIC and D("-135.2")+correction == D("-12.4"),
            "Table 1 printed arithmetic")
    return dict(reference=reference, table_correction=correction, table_rss=rss,
                systematic_supplied=SYSTEMATIC)


def reduce(folder):
    out = benchmark()
    f1, f2, f3, f4 = [source(folder, j) for j in range(1, 5)]
    require(f3[1] == ["cm", "1e-19", "1e-19", "", "1e-19/cm", "1e-19/cm"], "units")
    require(f2[0][14].startswith("2e") and f2[0][15].startswith("2d"), "panel labels")
    out["fig1_missing_cells"] = sum(not s for row in f1[2:] for s in row)
    out["fig4_pairs"] = len(f4[2])//2
    out["fig2"] = {name: fit_panel(f2[2:], j, width, scale) for name, j, width, scale in
                   [("a", 0, 4, 1000), ("b", 4, 3, 1), ("c", 7, 3, 1),
                    ("d", 10, 4, 1), ("e", 14, 3, 1)]}
    require([round(t, 1) for t in out["fig2"]["a"]["free"]] == [D("-0.7"), D("0.1")],
            "Fig. 2a oracle")
    runs, b, s = ([D(r[j]) for r in f3[2:]] for j in (3, 4, 5))
    require(runs == list(range(1, 15)), "run indices")
    m, u, chi = mean(b, s)
    stat = u*chi.sqrt()
    total = (stat**2 + SYSTEMATIC**2).sqrt()
    delta = m-out["reference"]
    pulls = [mean(b[:i]+b[i+1:], s[:i]+s[i+1:])[0] for i in range(len(b))]
    out["fig3a"] = dict(runs=len(b), mean=m, nominal=u, reduced_chi2=chi, scaled_stat=stat,
                       total=total, measurement_minus_reference=delta, residual_over_total=delta/total,
                       within_two_total=abs(delta) <= 2*total, leave_one_out=[min(pulls), max(pulls)])
    out["fig3b"] = fit_panel(f3[2:], 0, 3, 1)
    require("horizontal_error_corners" not in out["fig3b"], "no horizontal errors in 3b")
    require(round(m, 1) == D("-12.4") and round(stat, 1) == D("0.7")
            and round(chi, 2) == D("1.16") and round(total, 1) == D("2.6"), "Fig. 3a oracles")
    require(round(out["fig3b"]["origin"][0], 1) == D("-11.9"), "Fig. 3b central value")
    require(mean([-x for x in b], s) == (-m, u, chi), "numerator reversal")
    # Second arithmetic route. Exact rational normal equations and a pairwise
    # dispersion identity, with no rounded mean fed into the residual sum.
    values, weights = list(map(F, b)), [1/F(e)**2 for e in s]
    norm = sum(weights)
    center = sum(a*t for a, t in zip(values, weights))/norm
    pair_sum = sum(weights[i]*weights[j]*(values[i]-values[j])**2
                   for j in range(len(b)) for i in range(j))
    for exact, rounded in [(center, m), (pair_sum/norm/(len(b)-1), chi)]:
        require(abs(exact-F(rounded)) < F(1, 10**46), "rational cross-check")
    return out


def printable(result):
    return json.dumps(result, sort_keys=True, indent=2, default=lambda d: format(d, ".12f"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("data", type=Path, nargs="?", help="directory containing Fig1.csv through Fig4.csv")
    data = ap.parse_args().data
    print(printable(reduce(data) if data else benchmark()))
