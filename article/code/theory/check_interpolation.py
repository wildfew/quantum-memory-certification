"""Exhaust the binary probe characters and the signed stabilizer expansion in G.6."""
from itertools import combinations
from fractions import Fraction as F
from math import comb, prod
from collections import defaultdict
from check_rotated_screening import rotated_checks


def subsets(items,k):
    for j in range(min(len(items),k)+1):
        yield from combinations(items,j)


def check(d,k):
    generators = rotated_checks(d)['X']
    targets = {i*d+d//2 for i in range(d)}
    lists = [frozenset(j for j,g in enumerate(generators) if g>>i & 1)
             for i in range(d*d)]
    assert max(map(len,lists))==2
    D,observed = set(),{}
    for sites in subsets(range(d*d),k):
        u,union = frozenset(),frozenset()
        for i in sites:
            u = u ^ lists[i]
            union = union | lists[i]
        value=(-1)**len(targets.intersection(sites))
        assert observed.setdefault(u,value)==value
        D.update(map(frozenset,subsets(union,2*k)))
    coeff={}
    sigma=defaultdict(F)
    for U in D:
        c=sum((-1)**(len(U)-len(t))*observed.get(frozenset(t),1)
              for t in subsets(U,len(U)))
        coeff[U]=c
        if c:
            for t in subsets(U,len(U)):
                mask=0
                for j in t:
                    mask ^= generators[j]
                sigma[mask]+=F(c*(-1)**len(t),2**len(U))
    assert sum(sigma.values())==1
    assert sum(map(abs,sigma.values())) <= sum(comb(d*d,j)*9**j for j in range(k+1))
    assert max(g.bit_count() for g in sigma)<=6*k
    for u in D:
        assert sum(coeff[frozenset(t)] for t in subsets(u,len(u)))==observed.get(u,1)
    for sites in subsets(range(d*d),k):
        mask=sum(1<<i for i in sites)
        assert sum(v*(-1)**((mask&g).bit_count()) for g,v in sigma.items())==(-1)**len(targets.intersection(sites))
    print("Signed interpolation verified",d,k,len(D),len(sigma))


if __name__=="__main__":
    check(3,1)
    check(5,2)
    check(7,2)

