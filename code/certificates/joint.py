"""Joint syndrome and local-letter upper bounds. Run python -S -B certificates/joint.py.
Use --write to regenerate checks/joint.csv. All probabilities are exact Fractions.
"""
import argparse
import csv
import io
import json
from fractions import Fraction as F
from math import comb
from pathlib import Path
from finite_surface import graph, verify_witness

ROOT = Path(__file__).resolve().parents[1]


def exponent(d, j):
    if d == 5 and j == 2:
        return 3
    m = d // 3
    if not 1 <= j <= m:
        raise ValueError("number of windows outside range")
    return min((d + 1) // 2, (4 * j * m + m + j - 1) // (m + j))


def certificate(d, k, p):
    if d < 5 or d % 2 == 0 or not 1 <= k <= d*d or not 0 < p < F(3, 4):
        raise ValueError("bad distance, order or rate")
    x, n = 2 * p / 3, d * d
    mass = [(comb(n, l) * x**l * (1-x)**(n-l)) for l in range(n+1)]
    assert sum(mass) == 1
    results = []
    for j in range(1, min(k, max(d // 3, 2)) + 1):
        t = exponent(d, j)
        upper = 2 * sum(min(F(2*l, j), d)**j * mass[l] for l in range(t, n+1))
        results.append((min(upper, F(3, 4)), j, t))
    return min(results)


def geometry(d):
    # The incidence graph in any interior edge layer is a forest. Each
    # neighboring layer participates only through the incident check levels.
    for axis in "XZ":
        g = graph(d, axis)
        layers = [[e for e in g.edges if g.levels[e[0]] == r] for r in range(d)]
        assert all(len(row) == d for row in layers)
        for row in layers[1:-1]:
            parent = list(range(len(g.levels)))
            def find(i):
                while parent[i] != i:
                    i = parent[i]
                return i
            for u, v in row:
                assert find(u) != find(v)
                parent[find(v)] = find(u)
    # Single-site signed perturbation. Test every coordinate and syndrome.
    import sys
    sys.path.insert(0, str(ROOT / "theory"))
    from check_rotated_screening import rotated_checks
    checks = rotated_checks(d)
    col = [1 << (i*d + d//2) for i in range(d)]
    logical = sum(col)
    terms = [(logical, 2), (0, d-2)]
    for site in col:
        a, b = [m for m in checks["X"] if site & m]
        assert a & b == site
        terms.extend([(a, -1), (b, -1), (a ^ b, 1)])
    assert sum(c for _, c in terms) == 0
    assert all((m & z).bit_count() % 2 == 0 for m, _ in terms for z in checks["Z"])
    assert all(sum(c for m, c in terms if m >> i & 1) == 0 for i in range(d*d))
    assert all((m & ((1 << d)-1)).bit_count() % 2 == (m == logical) for m, _ in terms)


def exhaustive_small():
    # Directly sum all zero-syndrome residuals at d=5, including both logical
    # classes. This is independent of the choice of minimum chain.
    d = 5
    for axis in "XZ":
        g = graph(d, axis)
        incidence = [sum(1 << i for _, i in adj) for adj in g.adjacency[1:-1]]
        from check_rotated_screening import rotated_checks
        masks = rotated_checks(d)[axis] + [sum(1 << (d*i if axis == "X" else i) for i in range(d))]
        space = [0]
        for mask in masks:
            space += [m ^ mask for m in space]
        assert len(set(space)) == 8192
        for f in space:
            assert all((f & v).bit_count() % 2 == 0 for v in incidence)
            w = [0]*d
            for i, (u, _) in enumerate(g.edges):
                w[g.levels[u]] += (f >> i) & 1
            assert len(set(t % 2 for t in w)) == 1
            if w[0] % 2 == 0 and w[1] and w[3]:
                assert sum(w) >= 6


def table():
    data = json.loads((ROOT / "certificates/finite_surface.json").read_text(encoding="utf8"))
    f = io.StringIO()
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["d", "k", "p", "j", "exponent", "joint_upper", "marginal_lower",
                  "separation_lower", "joint_upper_display", "separation_display"])
    for d in (5, 7, 9, 11, 13):
        geometry(d)
        if d == 5:
            witness = {"full": [(axis, [j*d+i if axis == "X" else i*d+j for j in range(d)])
                                for axis in "XZ" for i in range(d)], "pairs": []}
            verify_witness(d, 2, {a: graph(d, a) for a in "XZ"}, witness)
        for p in map(F, data["rates"]):
            for k in (1, 2, 3, 4):
                upper, j, t = certificate(d, k, p)
                marginal = (1 - (1 - (2*p/3)**k)**d) / 2 if k <= (d+1)//2 else F(0)
                if d == 5 and k == 2:
                    assert p <= F(1, d*d)
                    marginal = max(marginal, 4*d*(p/3)**2)
                if d >= 7 and k >= 2:
                    row = next(r for r in data["distances"][str(d)]["orders"][str(k)]["rates"] if F(r["p"]) == p)
                    marginal = F(row["worst_lower"])
                    assert F(row["iid_lower"]) <= upper
                sep = max(F(1), marginal/upper)
                out.writerow([d, k, p, j, t, upper, marginal, sep, "%.9g" % upper, "%.9g" % sep])
                if p == F(1,10000) and k == 2:
                    print("d=%d: W2 >= %.9g  joint <= %.9g  ratio >= %.9g  t=%d" %
                          (d, marginal, upper, sep, t))
    exhaustive_small()
    return f.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    dest = ROOT / "checks/joint.csv"
    results = table()
    if args.write:
        dest.write_text(results, encoding="utf8")
    if results != dest.read_text(encoding="utf8"):
        raise RuntimeError("joint certificates differ")
    print("80 exact joint-bound rows, geometry and 16,384 distance-five residuals verified.")
