"""Verify pooled table entries and callable readout plans independently."""
from pathlib import Path
from random import Random
from fractions import Fraction as F
import json
from unittest import TestCase

from scipy.stats import binom, beta
from pooled import plan, block_bound, GROSS, TWO_GROSS


class Pooled(TestCase):
    def test_plans(self):
        for row in plan(GROSS, 2, 50, Random(127)):
            shot, sector, i, gate_i, wires_i, mask_i, j, gate_j, wires_j, mask_j = row
            self.assertIn(sector,("X","Z"))
            self.assertLess(i,j)
            for mask, wires in [(mask_i, wires_i), (mask_j,wires_j)]:
                self.assertTrue(0 < mask < 2**len(wires.split()))
        self.assertRaises(ValueError,block_bound,GROSS,2,100,101)
        self.assertEqual(1.,block_bound(GROSS,2,100,99))

    def test_manuscript(self):
        data = json.loads(Path(__file__).with_name("bb_pair_audit_results.json").read_text())
        for code,cycles,weight,coefficient,constant,ceilings in [
                (GROSS,2,5015376,38981504,9,[.0102,.394]),
                (TWO_GROSS,2,20066976,155967232,27,[.0136,.526]),
                (GROSS,12,180635616,1403952384,9,[.366,1.]),
                (TWO_GROSS,18,1625819040,12636313344,27,[1.,1.])]:
            obj = data[f"{2*code.half}_data_{cycles}_cycles"]
            N = 2*10**9
            for p,count,cap in zip((.0001,.001),(11,663),ceilings):
                theta = float(F(coefficient,25*weight)*F(str(p))**2)
                self.assertEqual(int(binom.ppf(.95,N,theta)),count)
                true_cap = min(1., 2*weight*beta.ppf(.95,count+1,N-count)/constant)
                found = block_bound(code, cycles, N, count)
                self.assertAlmostEqual(found,true_cap,places=7)
                self.assertLessEqual(found,cap)
                row = next(r for r in obj["pooled_hook_design_cases"]
                           if r["shots_total"]==N and r["p"]==p)
                self.assertEqual(row["design_count"],count)
                self.assertAlmostEqual(found,row["finite_shot_bound_at_design_count"],places=7)
