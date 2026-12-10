"""Numerical graph tests for the strict tail and the independent implementations."""
from fractions import Fraction as F
from random import Random
import unittest

from half_weight import exact_tail
from run_willow_weighted_records import weighted_tail_grid, GRID
from willow_paths import BoundaryGraph
from willow_simple_paths import grouped_probabilities, path_histograms, nonbacktracking_path_counts
from willow_walk_certificate import walk_enclosures


class GraphTest(unittest.TestCase):
    def test_complement_pairs(self):
        rng=Random(8312)
        for d in range(12):
            for _ in range(30):
                ps=[F(rng.randint(1,50),100) for _ in range(d)]
                lo,hi=weighted_tail_grid(tuple(p.as_integer_ratio() for p in ps if p<F(1,2)))
                t=exact_tail(ps)
                self.assertTrue(F(lo,GRID)<=t<=F(hi,GRID))
        self.assertEqual(grouped_probabilities([[0,1]],[F(1,5),F(1,3)]),[F(2,5)])

    def test_triangle(self):
        # One direct loop and a path of length two. Every additional trip around
        # the triangle gives two walks and no further simple boundary path.
        g=BoundaryGraph([((),1),((0,),0),((0,),1),((0,1),0),((1,2),0),((0,2),0)])
        hist=path_histograms(g,list(range(6)),11)
        self.assertEqual(hist,{1:{(0,):1},2:{(1,2):1}})
        self.assertEqual(path_histograms(g,[0,None,2,3,4,5],11),{1:{(0,):1}})
        nb=nonbacktracking_path_counts(g,11)
        self.assertEqual([nb[i] for i in range(1,12)],[1,1,0,0,2,0,0,2,0,0,2])
        p=F(1,10)
        z=F(3,5)
        walk=walk_enclosures(g,[p]*6,11)['by_cutoff']
        tail=z+z*z+2*z**5/(1-z**3)
        for i in range(12):
            tail-=nb.get(i,0)*z**i
            row=walk[str(i)]
            self.assertTrue(F(row['strict_tail_lower'])<=tail<=F(row['strict_tail_upper']))
            self.assertTrue(F(row['length_lower'])<=nb.get(i,0)*z**i<=F(row['length_upper']))

    def test_two_routes(self):
        g=BoundaryGraph([((0,),0),((2,),1),((0,1),0),((1,2),0),((0,2),0)])
        self.assertEqual(path_histograms(g,[0,0,1,1,2],8),{3:{(0,0,2):1},4:{(0,0,1,1):1}})
        self.assertEqual(path_histograms(g,[0,0,1,1,2],3),{3:{(0,0,2):1}})


if __name__=='__main__':
    unittest.main()
