"""Sanity checks for the finite lengths, including the odd-order interpolation."""
from collections import Counter
from fractions import Fraction as F
from math import comb, prod
from itertools import combinations, product
import unittest
from order_audit import centered_moment, gap, one_score, saving


def components(bits, edges):
    # Count component sizes in the graph induced by this support.
    unseen = set(bits)
    out = []
    while unseen:
        frontier = {unseen.pop()}
        size = 0
        while frontier:
            size += len(frontier)
            neighbors = {v for u in frontier for v in unseen if (u,v) in edges}
            frontier = neighbors
            unseen -= neighbors
        out.append(size)
    return out


class OrderTests(unittest.TestCase):
    def test_fold(self):
        for t in range(1,7):
            for p in [F(1,7), F(1,2)]:
                q = (1-p,p/3,p/3,p/3)
                total = sum(prod(q[i] for i in word)*max(0,word.count(1)-word.count(0))
                            for word in product(range(4),repeat=t))
                self.assertEqual(total,saving(t,p))
        gamma, mu = gap(100,20,F(1,10),{4:15})
        self.assertGreater(gamma,0)
        self.assertEqual(gamma+mu,F(1,10))
        self.assertRaises(ValueError, gap, 10,2,F(1,9),{4:3})

    def test_moments(self):
        for n, k, p in product([3,6,13],range(10),[F(0),F(2,13),F(1)]):
            v = sum(comb(n,t)*p**t*(1-p)**(n-t)*(F(t,n)-p)**k for t in range(n+1))
            self.assertEqual(v,centered_moment(n,p,k))

    def test_shot(self):
        n, p, j = 4, F(1,10), 4
        for b in range(n+1):
            for c in range(min(b,2)+1):
                gam,mu = gap(n,2,p,{2:1})
                # Average over ordered draws with replacement.
                avg = sum(one_score(n,j,p,gam,mu,[int(x < b) for x in s],c)
                          for s in product(range(n), repeat=j)) / n**j
                self.assertGreaterEqual(avg,int(b+c >= 2))

    def test_expansion(self):
        # Overlapping lists {i,i+1} on a path; first check the full
        # density, then all allowed test moments (including odd order).
        m = 6
        a = F(1,5)
        lists = [{i,i+1} for i in range(m-1)]
        edges = {(i,j) for s in lists for i in s for j in s if i!=j}
        sets = [s for i in range(m+1) for s in combinations(range(m),i)]
        sizes = {s:components(s,edges) for s in sets}
        for k in (1,2,3):
            allowed = [s for s in sets if any(set(s) <= set.union(*u)
                       for u in combinations(lists,k))]
            self.assertTrue(all(len(sizes[s])<=k for s in allowed))
            for t in [F(-1,2**60),F(1,2**60)]:
                moment = Counter()
                for x in product((0,1),repeat=m):
                    weight = a**sum(x)*(1-a)**(m-sum(x))
                    # chi_i(1)*chi_i(x) = (x_i-a)/a
                    den = sum(t**len(sizes[s])*prod((x[j]-a)/a for j in s)
                              for s in sets if max(sizes[s],default=0)<=2*k)
                    self.assertGreater(den,0)
                    for s in allowed:
                        moment[s] += weight*den*prod((x[j]-a)/(1-a) for j in s)
                for s in allowed:
                    self.assertEqual(moment[s],t**len(sizes[s]))


if __name__ == "__main__":
    unittest.main()
