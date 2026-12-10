"""Exact weighted half-tail probabilities for short logical cycles.

An odds pair (b,a) means u=a/(a+b), w=log(b/a). Nonpositive
decoder weights are replaced by zero before entering the comparison.
No floating-point weights or comparisons are used for event membership.
"""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate
from math import comb, prod, isqrt

UNIT = 10**30


def odds_for_caps(caps):
    """Convert exact positive caps to integer odds, including the weight-zero case."""
    result = []
    for val in caps:
        u = Fraction(val)
        if not 0 < u <= 1:
            raise ValueError("Caps must lie in (0,1]. Remove impossible edges first.")
        if u < Fraction(1, 2):
            result.append((u.denominator-u.numerator, u.numerator))
        else:
            result.append((1, 1))
    return result


def brute_tail(caps):
    """Independent exact reference using the entire binary sample space."""
    masses = [1]
    for b,a in odds_for_caps(caps):
        if a!=b:
            masses = [x*y for x in masses for y in (b,a)]
    return Fraction(sum(m for m,n in zip(masses,reversed(masses)) if m<=n),sum(masses))


def _key(x,y):
    # Integer buckets accelerate the search. Exact products decide any collision.
    return (x << 96)//(x+y)


class HalfTail:
    """Meet in the middle with cacheable half-path distributions."""
    def __init__(self, odds, cache_entries=8192):
        self.odds = tuple((int(b),int(a)) for b,a in odds)
        if any(not b>=a>0 for b,a in self.odds):
            raise ValueError("Use integer odds b>=a>0 and clip zero-weight edges.")
        self.left = lru_cache(maxsize=cache_entries)(self._left)
        self.right = lru_cache(maxsize=cache_entries)(self._right)
        self.beta = tuple(isqrt((4*a*b*UNIT**2)//((a+b)**2)) for b,a in self.odds)

    def clear(self):
        self.left.cache_clear()
        self.right.cache_clear()

    def _atoms(self, ids):
        # An atom is (assignment mass, complement mass, multiplicity).
        # All atoms on this side share one integer denominator.
        atoms = [(1,1,1)]
        den = 1
        for i,count in Counter(ids).items():
            b,a = self.odds[i]
            if a == b:
                continue
            den *= (a+b)**count
            if count == 1:
                atoms = [(m*t,n*s,c) for m,n,c in atoms for t,s in ((a,b),(b,a))]
            else:
                products = [a**j*b**(count-j) for j in range(count+1)]
                factors = [(v,products[count-j],comb(count,j)) for j,v in enumerate(products)]
                atoms = [(m*t,n*s,c*r) for m,n,c in atoms for t,s,r in factors]
        return den,atoms

    def _left(self, ids):
        den, atoms = self._atoms(ids)
        return den, [(_key(n,m),m,n,c) for m,n,c in atoms]

    def _right(self, ids):
        den, atoms = self._atoms(ids)
        items = sorted((_key(x,y),x,y,c) for x,y,c in atoms)
        keys = [t[0] for t in items]
        sums = list(accumulate((x*c for _,x,y,c in items),initial=0))
        return den, keys, sums, items

    def ratio(self, ids):
        """Unreduced rational probability, with every half-weight tie included."""
        split = len(ids)//2
        dl,left = self.left(ids[:split])
        dr,keys,prefix,right = self.right(ids[split:])
        total = 0
        for k,m,n,c in left:
            # m*x <= n*y iff x/(x+y) <= n/(m+n).
            j = bisect_left(keys,k)
            subtotal = prefix[j]
            while j < len(keys) and keys[j] == k:
                _,x,y,count = right[j]
                if m*x <= n*y:
                    subtotal += x*count
                j += 1
            total += c*m*subtotal
        return total,dl*dr

    def summarize(self, hist):
        """Bracket the exact sum and the matched Chernoff sum on this same path set."""
        n = exact_lo = exact_hi = old_lo = old_hi = 0
        for ids,multiplicity in hist.items():
            if type(multiplicity) is not int or multiplicity < 1 or not ids:
                raise ValueError("Invalid path histogram")
            n += multiplicity
            num,den = self.ratio(ids)
            q,r = divmod(UNIT*multiplicity*num,den)
            exact_lo += q
            exact_hi += q+bool(r)
            # Enclose each product using directed integer arithmetic.
            scale = UNIT**(len(ids)-1)
            old_lo += multiplicity*prod(self.beta[i] for i in ids)//scale
            old_hi += (multiplicity*prod(self.beta[i]+1 for i in ids)+scale-1)//scale
        if exact_lo>old_hi:
            raise ArithmeticError("A half tail exceeded its Chernoff bound")
        return dict(paths=n,types=len(hist),exact_lo=exact_lo,exact_hi=exact_hi,
                    chernoff_lo=old_lo,chernoff_hi=old_hi)


def exact_tail(caps):
    solver=HalfTail(odds_for_caps(caps),cache_entries=0)
    return Fraction(*solver.ratio(tuple(range(len(solver.odds)))))

