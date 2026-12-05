import unittest
from itertools import product
from fractions import Fraction as F
import adaptive


class Screening(unittest.TestCase):
    def test_prefix(self):
        # Exhaustive survival and expected read lengths.
        for k in [None, *range(9)]:
            total=hit=queries=F(0)
            for bits in product([0,1],repeat=8):
                if k is not None and sum(bits)!=k:
                    continue
                mass = F(1,4)**sum(bits)*F(3,4)**(8-sum(bits)) if k is None else F(1)
                total+=mass
                for j,h in zip((2,4,8),(1,2,3)):
                    if sum(bits[:j])<h:
                        break
                else:
                    hit+=mass
                queries+=j*mass
            self.assertEqual(adaptive.screen(8,F(1,4),(2,4,8),(1,2,3),k),(hit/total,queries/total))

    def test_example(self):
        d=adaptive.example()
        self.assertLess(d["any_alarm_union_bound"],0.012)
        self.assertGreater(d["min_detection"],.72421)
        self.assertAlmostEqual(d["expected_queries"],19.54263820048)
        self.assertLess(d["no_alarm_upper95"],4.137e-5)
