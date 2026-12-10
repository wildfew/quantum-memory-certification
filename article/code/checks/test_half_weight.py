"""Standard-library checks for the weighted half-tail calculation and Tables I1–I2."""
from decimal import Decimal, ROUND_CEILING
from fractions import Fraction as F
import json
from math import comb, isclose
from pathlib import Path
from random import Random
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
DEVICE = ROOT/'code/device'
sys.path.insert(0,str(DEVICE))
from half_weight import exact_tail, brute_tail, HalfTail, odds_for_caps, UNIT


def load(name):
    return json.loads((DEVICE/'results'/name).read_text(encoding='utf8'))


def up(x):
    return str(Decimal(x).quantize(Decimal('.00001'),rounding=ROUND_CEILING))


def table(label):
    body=(ROOT/'PAPER_A.md').read_text(encoding='utf8')
    lines=body.split(f'**Table {label}.')[1].split('\n\n')[1].splitlines()[2:]
    return [[s.strip() for s in row.strip('|').split('|')] for row in lines]


class HalfWeight(unittest.TestCase):
    def test_binomial(self):
        for d in range(1,12):
            p=F(1,20)
            tail=sum(comb(d,j)*p**j*(1-p)**(d-j) for j in range((d+1)//2,d+1))
            self.assertEqual(exact_tail([p]*d),tail)

    def test_ties(self):
        a=F(1,5)
        self.assertEqual(exact_tail([]),1)
        self.assertEqual(exact_tail([F(1,2),F(2,3)]),1)
        self.assertEqual(exact_tail([a,F(4,5)]),a)
        self.assertEqual(exact_tail([a,a]),1-(1-a)**2)
        # These two odds land in the same integer search bucket.
        for delta in [F(1,10**50),-F(1,10**50)]:
            self.assertEqual(exact_tail([a,a+delta]),min(a,a+delta))
        self.assertEqual(exact_tail([F(1,7),F(1,3),F(1,4)]),
                         brute_tail([F(1,7),F(1,3),F(1,4)]))

    def test_mixed_caps(self):
        rng=Random(1729)
        caps=[F(k,30) for k in [1,2,3,4,5,6,8,11,15,19]]
        solver=HalfTail(odds_for_caps(caps))
        for d in range(1,12):
            for _ in range(32):
                ids=tuple(sorted(rng.choices(range(len(caps)),k=d)))
                expected=brute_tail([caps[i] for i in ids])
                self.assertEqual(F(*solver.ratio(ids)),expected)
                s=solver.summarize({ids:17})
                self.assertLessEqual(F(s['exact_lo'],UNIT),expected*17)
                self.assertGreaterEqual(F(s['exact_hi'],UNIT),expected*17)
                self.assertLessEqual(s['exact_lo'],s['chernoff_hi'])

    def test_nominal(self):
        data=load('willow_short_cycles.json')
        rows=data['records']
        legacy=load('willow_v8_results.json')['records']
        self.assertEqual([r['config'] for r in rows],[r['config'] for r in legacy])
        self.assertEqual(data['integer_units'],UNIT)
        self.assertEqual([r['cutoff'] for r in rows],[7,7,9,9,9,9])
        self.assertEqual([r['first_tail_below_half'] for r in rows],[4,4,15,15,121,115])
        formatted=[]
        for r,b in zip(rows,legacy):
            d=r['distance']
            h=r['by_length']
            u,lo=r['upper'],r['lower']
            self.assertEqual(r['simple_paths'],sum(s['paths'] for s in h.values()))
            old=b['independent_scale']['1']
            self.assertEqual(old['shortest_paths']['count'],h[str(d)]['paths'])
            self.assertTrue(isclose(old['shortest_paths']['sum_lower'],h[str(d)]['chernoff_hi']/UNIT,rel_tol=1e-9))
            self.assertLessEqual(float(lo['walk']),old['full_resolvent']['resolvent_upper'])
            self.assertGreaterEqual(float(u['walk']),old['full_resolvent']['prefix_lower'])
            self.assertLess(F(u['hybrid']),F(lo['walk']))
            self.assertEqual(F(u['hybrid'])<F(1,2),d==3)
            self.assertEqual(F(lo['strict_tail'])>F(1,2),d>3)
            self.assertEqual(F(u['optimal']),min(F(1,2),F(u['hybrid'])))
            for label,key in [('exact','short_exact'),('chernoff','short_chernoff')]:
                self.assertLessEqual(F(lo[key]),F(sum(x[label+'_lo'] for x in h.values()),UNIT))
                self.assertGreaterEqual(F(u[key]),F(sum(x[label+'_hi'] for x in h.values()),UNIT))
            self.assertLessEqual(F(lo['short_exact'])+F(lo['strict_tail']),F(u['hybrid']))
            self.assertLessEqual(F(lo['hybrid']),F(u['short_exact'])+F(u['strict_tail']))
            formatted.append([str(d),r['basis'],str(r['cutoff']),f"{r['simple_paths']:,}"]+
                [up(u[k]) for k in ('walk','short_chernoff','short_exact','strict_tail','hybrid')])
        self.assertEqual(table('I1'),formatted)

    def test_records(self):
        data=load('willow_weighted_records.json')
        legacy=load('willow_v8_results.json')
        contrast={(r['file'],str(float(r['J']))):r for r in load('contrast.json')}
        self.assertEqual(data['heldout_parity_block_tests'],87930)
        self.assertEqual(data['pooled_parity_tests'],13026)
        cases=[]
        formatted=[]
        for r,b in zip(data['records'],legacy['records']):
            self.assertEqual(r['config'],b['config'])
            for block,original in zip(r['blocks'],b['heldout_blocks']):
                for field in ('harmony_failures','start_zero_index','stop_exclusive'):
                    self.assertEqual(block[field],original[field])
                cases.extend(block['by_interaction'].values())
            row=[str(r['distance']),r['basis']]
            for J in ('0','0.1'):
                pair=r['pooled'][J]['with_xor_contrast']
                before=contrast[(r['config'],str(float(J)))]['shortest_sum']
                self.assertTrue(isclose(float(pair['chernoff_sum_upper']),before,rel_tol=1e-9))
                cases.extend(r['pooled'][J].values())
                if J=='0':
                    row.append(f"{pair['shortest_path_count']:,}")
                row.extend(up(pair[k]) for k in ('chernoff_sum_upper','weighted_sum_upper'))
            formatted.append(row)
        self.assertEqual(len(cases),114)
        self.assertEqual(sum(c['zero_weight_logical_cycle'] for c in cases),4)
        for c in cases:
            self.assertEqual(c['risk_upper'],0.5)
            self.assertEqual(c['shortest_path_count'],c['paths_evaluated'])
            self.assertTrue(0<c['first_prefix_at_half']<=c['paths_evaluated'])
            self.assertGreater(F(c['weighted_sum_lower']),F(1,2))
            self.assertLess(F(c['weighted_sum_upper']),F(c['chernoff_sum_lower']))
        self.assertEqual(table('I2'),formatted)


if __name__=='__main__':
    unittest.main()
