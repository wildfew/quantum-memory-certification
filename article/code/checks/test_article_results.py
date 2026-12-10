"""Cross-check manuscript claims against exact and device certificates."""
from pathlib import Path
from fractions import Fraction as F
import json
import math
import unittest

ROOT=Path(__file__).resolve().parents[2]
TEXT=(ROOT/'PAPER_A.md').read_text(encoding='utf8')
RESULTS=ROOT/'code/device/results'

class ArticleChecks(unittest.TestCase):
    def test_optimal_risks(self):
        for d in (20,10,7):
            data=json.loads((ROOT/f'code/pairs/d3_p3_{d}.json').read_text())
            self.assertEqual(F(data['p']),F(3,d))
            self.assertEqual(len(data['syndromes']),256)
            # Here q(I)=(d-3)/d and q(X)=q(Y)=q(Z)=1/d.
            success=sum(F(dict(row['primal'][1])[1024],row['primal'][0])
                        for row in data['syndromes'].values())/d**9
            err=1-success
            self.assertIn(r'\frac{%d}{%d}'%(err.numerator,err.denominator),TEXT)

    def test_edge_contrasts(self):
        data=json.loads((RESULTS/'contrast.json').read_text())
        rows=[r for r in data if r['J']==.1]
        self.assertEqual(len(rows),6)
        self.assertEqual(sum(r['improved'] for r in rows),10508)
        self.assertEqual(sum(r['interior'] for r in rows),10546)
        self.assertTrue(all(r['parities']==13026 and r['shortest_sum']>29 for r in rows))
        self.assertEqual(rows[-1]['best_pair'],[1362,1410])
        self.assertEqual(rows[-1]['best_counts'],[3337,3335,5218])
        self.assertEqual([math.ceil(x*100000) for x in rows[-1]['best_caps']],[17673,8497])
        for r in rows:
            for key in ('med_single','med_pair'):
                self.assertIn(f"{r[key]:.4f}",TEXT)

    def test_scope(self):
        models=json.loads((RESULTS/'willow_v8_results.json').read_text())
        self.assertEqual(models['heldout_parity_block_tests'],87930)
        self.assertEqual(len(models['records']),6)
        for r in models['records']:
            sim=r['nominal_greedy_decoder_simulation']
            self.assertLess(sim['upper_95_simultaneous'],.064)
            self.assertEqual(sim['shots'],6000)
            self.assertEqual(r['rounds'],30)
            self.assertEqual(r['shots'],50000)
            self.assertIn(f"{r['harmony_failures']:,}",TEXT)
            self.assertLess(r['independent_scale']['1']['full_resolvent']['contraction_upper'],1)
            self.assertGreater(r['independent_scale']['1']['prefix_lower'],.5)
            if r['distance']==7:
                self.assertLess(r['independent_scale']['0.5']['risk_upper'],.030)
                br=r['scale_crossing_brackets']['0.1']
                self.assertTrue(.620 < br['strictly_below'] <= br['at_or_above'] < .622)
                self.assertGreater(r['conditional_cap_control']['0.1']['spectral_radius_lower'],1.07)
            self.assertEqual(len(r['heldout_blocks']),5)
            for b in r['heldout_blocks']:
                self.assertEqual(set(b['by_interaction']),{'0','0.1','0.7'})
                for v in b['by_interaction'].values():
                    self.assertEqual(v['risk_upper'],.5)

if __name__=='__main__':
    unittest.main()

