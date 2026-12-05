"""Exact prefix-screen probabilities under iid letters and worst failing weight."""
from math import comb, expm1, log
from fractions import Fraction as F
from collections import defaultdict


def screen(n, p, levels, thresholds, faults=None):
    """Uniform permutation. Stop with no alarm below any count threshold."""
    if len(levels) != len(thresholds) or not levels:
        raise ValueError("Specify one threshold per level")
    if faults is not None and not 0 <= faults <= n:
        raise ValueError("Invalid fixed weight")
    live = {0: F(1)}
    t = 0
    cost = F(0)
    for end, h in zip(levels, thresholds):
        if not t < end <= n:
            raise ValueError("Use strictly increasing prefix sizes at most n")
        m = end-t
        cost += sum(live.values())*m
        nxt = defaultdict(F)
        if faults is None:
            mass = [comb(m, j)*p**j*(1-p)**(m-j) for j in range(m+1)]
        else:
            den = comb(n-t, m)
        for x, prob in live.items():
            for j in range(max(0,h-x), m+1):
                if faults is None:
                    weight = mass[j]
                else:
                    remain = faults-x
                    weight = F(comb(remain,j)*comb(n-t-remain,m-j),den)
                if weight:
                    nxt[x+j] += prob*weight
        live = nxt
        t = end
    return sum(live.values(), F(0)),cost


def example():
    n, d, p = 1000, 200, F(1,100)
    N = 100000
    levels = (16,32,64,128,256)
    thresholds = (1,2,4,7,14)
    null, cost = screen(n,p,levels,thresholds)
    sensitivity, _ = screen(n,p,levels,thresholds,d//2)
    assert N*null < F(1,20)
    return dict(n=n,d=d,shots=N,levels=levels,thresholds=thresholds,
                reference_alarm=float(null),expected_queries=float(cost),
                min_detection=float(sensitivity),any_alarm_union_bound=float(N*null),
                no_alarm_upper95=-expm1(log(.05)/N)/float(sensitivity))


if __name__ == "__main__":
    print(example())
