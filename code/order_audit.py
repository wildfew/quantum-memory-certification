"""Fixed-order certificates for a stabilizer memory, with exact population arithmetic.

Read shots from an optional CSV containing exactly order=2*r independently drawn
indices per execution, with replacement. Provide fault bits x0,...,x{order-1}
at these draws and a column 'leader' containing the minimum syndrome correction
weight when using --packing. A repeated index must have the same answer.
The caller is responsible for the sampling design and a valid distance,
disjoint stabilizer packing and syndrome minimum. See README.md for the model.
"""
import argparse
import csv
import json
from fractions import Fraction as F
from math import comb, log, sqrt, prod


def saving(t, p):
    """Mean positive weight saving on one check of weight t."""
    if not isinstance(t, int) or t < 1 or not 0 <= p <= 1:
        raise ValueError("invalid check weight or probability")
    p = F(p)
    return sum((i-j)*comb(t, i)*comb(t-i, j)*(p/3)**i*(1-p)**j*
               (2*p/3)**(t-i-j) for i in range(1, t+1)
               for j in range(min(i-1, t-i)+1))


def gap(n, d, p, packing):
    if not 1 <= d <= n or not 0 <= p <= 1:
        raise ValueError("invalid distance or probability")
    if any(t < 1 or count < 1 for t,count in packing.items()):
        raise ValueError("invalid multiplicity")
    if sum(t*count for t,count in packing.items()) > n:
        raise ValueError("packing cannot be disjoint")
    mu_max = F(p) - sum(count*saving(t,p) for t,count in packing.items()) / F(n)
    return F(d,n) - F(p) - mu_max, mu_max


def centered_moment(n, p, order):
    """Exact binomial moment of (W/n-p); polynomial time in order."""
    if n < 1 or order < 0:
        raise ValueError("invalid n or order")
    p = F(p)
    # Multiplication by W maps (W)_j to (W)_{j+1} + j(W)_j.
    weights = [F(1)]
    for _ in range(order):
        nxt = [F(0)] * (len(weights)+1)
        for j, a in enumerate(weights):
            nxt[j] += a*(F(j,n)-p)
            nxt[j+1] += a/n
        weights = nxt
    factor, result = F(1), F(0)
    for j, a in enumerate(weights):
        result += a*factor
        factor *= (n-j)*p
    return result


def one_score(n, order, p, delta, mu_max, xs, leader=None):
    """Bound failure by the mean of this (possibly signed) score."""
    if (order < 2 or order % 2 or n <= 0 or delta <= 0 or len(xs) != order
            or any(x not in (0,1) for x in xs)):
        raise ValueError("invalid shot, order, or gap")
    if leader is not None and not 0 <= leader <= n:
        raise ValueError("invalid syndrome minimum")
    extra = int(leader is not None and F(leader,n) > mu_max + delta/2)
    return extra + prod(F(x)-p for x in xs)*(2/delta)**order


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--p", type=F, required=True)
    ap.add_argument("--order", type=int, default=2)
    ap.add_argument("--packing", default="{}", help="JSON mapping check weights to counts")
    ap.add_argument("--shots", help="CSV of fault bits, optionally with syndrome minimum")
    ap.add_argument("--alpha", type=F, default=F(1,20))
    args = ap.parse_args()
    packing = {int(t): count for t,count in json.loads(args.packing).items()}
    if any(type(c) is not int for c in packing.values()):
        ap.error("packing counts must be integers")
    n,d,p,j = args.n, args.d, args.p, args.order
    if j < 2 or j % 2 or not 0 < args.alpha < 1:
        ap.error("need an even order >=2 and 0<alpha<1")
    delta, mu = gap(n,d,p,packing)
    if delta <= 0:
        ap.error("nonpositive guaranteed gap; this certificate is inconclusive")
    moment = centered_moment(n,p,j)
    answer = dict(leader_mean_upper=str(mu), gap=str(delta), central_moment=str(moment))
    if not packing:
        answer["population_risk_upper"] = str(min(1, moment*(2/delta)**j))
    if args.shots:
        count, total = 0,F(0)
        with open(args.shots, encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                xs = [int(row["x%d" % i]) for i in range(j)]
                lead = int(row["leader"]) if packing else None
                total += one_score(n,j,p,delta,mu,xs,lead)
                count += 1
        if not count:
            ap.error("empty shot file")
        width = 2*(2/delta)**j + bool(packing)
        bound = float(total/count) + float(width)*sqrt(-log(float(args.alpha))/(2*count))
        answer.update(num_shots=count, mean_score=str(total/count),
                      risk_upper_float=min(1.,max(0.,bound)))
    print(json.dumps(answer,indent=2))


if __name__ == "__main__":
    main()
