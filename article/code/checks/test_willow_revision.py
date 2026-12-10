"""Check the Willow display against exact likelihood tests, raw counts and path sums."""
import csv
from decimal import Decimal, ROUND_CEILING
from fractions import Fraction as F
from itertools import product
import json
from math import prod
from pathlib import Path
from statistics import median
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
DEVICE = ROOT/'code'/'device'
RESULTS = DEVICE/'results'
sys.path.insert(0, str(DEVICE))
from willow_intervals import SCALE, alpha_per_tail, kl_endpoint
from willow_union import shortest_union


def records(filename):
    return json.loads((RESULTS/filename).read_text(encoding='utf8'))['records']


def round_up(value):
    return str(Decimal(str(value)).quantize(Decimal('.00001'), rounding=ROUND_CEILING))


class WillowRevision(unittest.TestCase):
    def test_kl_endpoints_are_outward(self):
        alpha = alpha_per_tail(13026)
        self.assertLessEqual(F(alpha), F(1, 40 * 13026))
        for n in (1, 9, 37):
            for k in sorted({0, 1, n//2, n-1, n}):
                p = F(k, n)
                def likelihood_ratio(q):
                    return q**k*(1-q)**(n-k) / (p**k*(1-p)**(n-k))
                for upper in (False, True):
                    q = F(kl_endpoint(k, n, alpha, upper=upper))
                    self.assertEqual((q * SCALE).denominator, 1)
                    self.assertEqual(q, 1-F(kl_endpoint(n-k, n, alpha, upper=not upper)))
                    if q in (0, 1) and q == p:
                        continue
                    self.assertLessEqual(likelihood_ratio(q), F(alpha))
                    inward = q + F(-1 if upper else 1, SCALE)
                    self.assertGreater(likelihood_ratio(inward), F(alpha))

    def test_overlapping_event_union_against_all_assignments(self):
        caps = [F(1, 4), F(1, 2), F(1, 4), F(1, 5), F(1, 3), F(1, 2), F(1, 4)]
        paths = [(0, 1, 2), (0, 3, 4), (6, 5, 2)]
        total = F(0)
        for bits in product((0, 1), repeat=len(caps)):
            weights = [p if x else 1-p for x, p in zip(bits, caps)]
            if any(prod(weights[i] for i in route) <= prod(1-weights[i] for i in route)
                   for route in paths):
                total += prod(weights)
        self.assertEqual(shortest_union(paths, caps), total)
        self.assertEqual(shortest_union(list(reversed(paths)), caps), total)

    def test_table_and_paired_decoders(self):
        bounds = records('willow_short_cycles.json')
        weighted = records('willow_weighted_records.json')
        decoder = records('willow_comparison.json')
        labeled = records('willow_label_bounds.json')
        manuscript = (ROOT/'PAPER_A.md').read_text(encoding='utf8')
        table = manuscript.split('**Table 3.')[1].split('\n\n')[1].splitlines()[2:]
        self.assertEqual((len(table), len(bounds), len(weighted), len(decoder)), (6, 6, 6, 6))
        self.assertEqual(len(labeled),len(table))
        for displayed, prior, result, obs, scores in zip(table, bounds, weighted, decoder, labeled):
            self.assertEqual(prior['config'], scores['config'])
            self.assertEqual(prior['config'], result['config'])
            self.assertEqual(prior['config'], obs['config'])
            self.assertEqual((obs['sim_shots'],obs['hardware_start_zero_index'],obs['hardware_shots']),
                             (6000, 25000, 25000))
            self.assertEqual((obs['full_file_preparations'],obs['hardware_evaluation_preparations']),(10,5))
            pair = result['pooled']['0.1']['with_xor_contrast']
            counts = obs['paired']
            self.assertEqual(sum(counts.values()), obs['hardware_shots'])
            self.assertEqual(counts['both_wrong']+counts['only_greedy_wrong'], obs['hardware_greedy_misses'])
            self.assertEqual(counts['both_wrong']+counts['only_harmony_wrong'], obs['hardware_harmony_misses'])
            if obs['distance'] == 3:
                union = pair['event_union']
                self.assertEqual(union['paths'], 183)
                low, high = F(union['lower']), F(union['upper'])
                self.assertLess(F(1, 2), low)
                self.assertLessEqual(low, high)
                self.assertLessEqual(high-low, F(1,10**20))
            def percent(value):
                endpoint = (Decimal(str(value))*100).quantize(Decimal('.001'),rounding=ROUND_CEILING)
                return format(endpoint.normalize(),'f')+'%'
            expected = [str(obs['distance']), obs['basis'], percent(prior['upper']['optimal']),
                        round_up(pair['weighted_sum_upper']), percent(pair['risk_upper']),
                        str(obs['sim_greedy_misses'])]
            for rule in ('projected_greedy','projected_matching','archived_harmony'):
                pool = scores['by_decoder'][rule]['pooled']
                expected.append(f"{pool['misses']:,} ({pool['upper_percent_rounded_up']}%)")
            self.assertEqual(scores['by_decoder']['projected_greedy']['pooled']['misses'],
                             obs['hardware_greedy_misses'])
            self.assertEqual(scores['by_decoder']['archived_harmony']['pooled']['misses'],
                             obs['hardware_harmony_misses'])
            self.assertEqual([c.strip() for c in displayed.strip('|').split('|')], expected)

    def test_labeled_endpoints(self):
        analysis = json.loads((RESULTS/'willow_label_bounds.json').read_text(encoding='utf8'))
        self.assertEqual(analysis['simultaneous_family'], 108)
        alpha = Decimal(analysis['noncoverage_per_endpoint'])
        self.assertLessEqual(108*F(alpha), F(1,20))
        endpoint_count = 0
        for record in analysis['records']:
            self.assertEqual(record['first_archive_row_one_based'], 25001)
            for rule in record['by_decoder'].values():
                pool, blocks = rule['pooled'], rule['blocks']
                self.assertEqual([b['archive_block'] for b in blocks], list(range(6,11)))
                self.assertEqual(len({b['sweep_hex_little_endian'] for b in blocks}), 5)
                self.assertTrue(all(b['shots']==5000 for b in blocks))
                self.assertEqual(sum(b['misses'] for b in blocks), pool['misses'])
                self.assertEqual(pool['shots'], 25000)
                for item in [pool]+blocks:
                    upper = kl_endpoint(item['misses'], item['shots'], alpha, upper=True)
                    self.assertEqual(upper, Decimal(item['upper_fraction']))
                    pct = (100*upper).quantize(Decimal('.01'), rounding=ROUND_CEILING)
                    self.assertEqual(str(pct), item['upper_percent_rounded_up'])
                    endpoint_count += 1
                self.assertEqual(max(Decimal(b['upper_percent_rounded_up']) for b in blocks),
                                 Decimal(rule['max_block_upper_percent_rounded_up']))
        self.assertEqual(endpoint_count,108)

    def test_detector_only_cuts(self):
        comparison = json.loads((RESULTS/'willow_detector_cut.json').read_text(encoding='utf8'))
        self.assertEqual(comparison['covered_parity_family'],13026)
        self.assertEqual(len(comparison['records']),6)
        independent = {}
        for r in comparison['records']:
            cases = {c['lambda']: c for c in r['cases']}
            self.assertEqual(set(cases), {'0','0.1'})
            self.assertEqual(Decimal(cases['0.1']['optimal_upper_clipped_percent']),50)
            independent[r['config']] = Decimal(cases['0']['optimal_upper_clipped_percent'])
        self.assertEqual(min(independent, key=independent.get), 'd3_at_q6_7/Z/r30')
        self.assertEqual(min(independent.values()), Decimal('49.99380965'))

    def test_projection_timing_table(self):
        data = json.loads((RESULTS/'willow_projection_benchmark.json').read_text(encoding='utf8'))
        device_labels = {r['config']: r for r in records('willow_label_bounds.json')}
        text = (ROOT/'PAPER_A.md').read_text(encoding='utf8')
        rows = text.split('**Table 4.')[1].split('\n\n')[1].splitlines()[2:]
        self.assertEqual(len(rows), len(data['records']))
        self.assertEqual(set(device_labels), {r['check']['config'] for r in data['records']})
        for line, entry in zip(rows, data['records']):
            check = entry['check']
            label = device_labels[check['config']]
            self.assertEqual(check['shots'], 25000)
            self.assertEqual(check['misses']['projected'],label['by_decoder']['projected_matching']['pooled']['misses'])
            sessions = entry['timing_sessions']
            self.assertEqual([len(s) for s in sessions],[8,8])
            ms = {p: median(t[p]['batch_ns'] for s in sessions for t in s)/1e6
                  for p in ('full','projected')}
            frac = 100*(1-ms['projected']/ms['full'])
            self.assertEqual(ms, entry['summary']['median_batch_ms'])
            self.assertAlmostEqual(frac, entry['summary']['time_saved_percent'])
            self.assertEqual(check['disagreements']==0,
                             check['prediction_sha256']['full']==check['prediction_sha256']['projected'])
            expected = [str(check['distance']),check['basis'],
                        f"{label['detectors_recorded']:,} → {label['detectors_projected']:,}",
                        f"{ms['full']:.1f}",f"{ms['projected']:.1f}",f'{frac:.2f}%',
                        f"{check['disagreements']:,}"]
            self.assertEqual(expected,[c.strip() for c in line.strip('|').split('|')])

    def test_preparation_records(self):
        with (RESULTS/'willow_d56_blocks.csv').open(encoding='utf8', newline='') as f:
            blocks = list(csv.DictReader(f))
        self.assertEqual(len(blocks), 50)
        prep = json.loads((RESULTS/'willow_comparison.json').read_text(encoding='utf8'))['preparation']
        self.assertEqual(prep['tested_rules'], 12)
        self.assertEqual(prep['matching_rules'], [[28,35,'equal']])
        for rounds in (10,13,30,50,70):
            rows = [r for r in blocks if int(r['rounds']) == rounds]
            self.assertEqual(len({r['sweep_hex_le'] for r in rows}),10)
            self.assertEqual(prep['by_duration'][str(rounds)]['matching_blocks'],10)
            for i, row in enumerate(rows):
                self.assertEqual((int(row['shots']),int(row['start_zero_index'])),(5000, i*5000))
                bits = int.from_bytes(bytes.fromhex(row['sweep_hex_le']), 'little')
                for b in (28,29,35,36):
                    self.assertEqual((bits>>b)&1,int(row[f'bit_{b}']))
                self.assertEqual(row['bit_28']==row['bit_35'], int(row['d56_fires'])>2500)
        self.assertEqual([int(r['d56_fires']) for r in blocks if r['rounds']=='30'],
                         [4036,4123,3906,3946,1214,1207,1165,1107,855,893])


if __name__ == '__main__':
    unittest.main()
