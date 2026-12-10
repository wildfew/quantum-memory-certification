"""Rebuild the nominal short-cycle calculation from the six packaged dictionaries."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
from pathlib import Path

from half_weight import HalfTail, UNIT, odds_for_caps
from run_willow import config_rows, verify_inputs
from willow_simple_paths import (boundary_distance, grouped_probabilities,
                                 nonbacktracking_path_counts, path_histograms)
from willow_walk_certificate import walk_enclosures

HERE = Path(__file__).resolve().parent
BUDGET = 40_000_000


def short_sums(row, cutoff):
    p = grouped_probabilities(row['group_members'], row['probabilities'])
    types = sorted(set(p))
    codes = {value: i for i, value in enumerate(types)}
    hist = path_histograms(row['graph'], [codes[x] for x in p], cutoff)
    solver = HalfTail(odds_for_caps(types))
    out = {}
    for length in sorted(hist):
        h = hist.pop(length)
        r = solver.summarize(h)
        out[str(length)] = r
        print(row['path'], length, r['paths'], r['types'], r['exact_hi']/UNIT, flush=True)
        del h
    solver.clear()
    return out


def endpoint(x, up, places=8):
    v = Fraction(x) * 10**places
    n = -(-v.numerator // v.denominator) if up else v.numerator // v.denominator
    return f'{n//10**places}.{n%10**places:0{places}d}'


def layout(row):
    d = boundary_distance(row['graph'])
    assert d == row['metadata']['distance']
    walks = nonbacktracking_path_counts(row['graph'], d+4)
    L = max(i for i in walks if sum(walks[j] for j in range(1,i+1)) <= BUDGET)
    assert L >= d
    return d, walks, L


def combine(row, sums):
    d, counts, L = layout(row)
    assert set(sums) == {str(i) for i in range(d,L+1)}
    p = grouped_probabilities(row['group_members'], row['probabilities'])
    walk = walk_enclosures(row['graph'], p, max_cutoff=124)
    table = walk['by_cutoff']
    first = walk['first_cutoff_tail_below_half']
    assert walk['first_cutoff_is_minimal'] and first is not None
    assert sums[str(d)]['paths'] == counts[d]
    for i, s in sums.items():
        assert 0 < s['paths'] <= counts[int(i)]
        assert s['exact_hi'] <= s['chernoff_lo']
        assert Fraction(s['chernoff_lo'], UNIT) <= Fraction(table[i]['length_upper'])
    def total(field):
        return Fraction(sum(v[field] for v in sums.values()), UNIT)
    result = dict(config=row['path'], distance=d, basis=row['metadata']['basis'],
                  cutoff=L, walks_by_length={str(k):v for k,v in counts.items()},
                  simple_paths=sum(v['paths'] for v in sums.values()), by_length=sums,
                  first_tail_below_half=first)
    for side, suffix, up in [('lower','lo',False),('upper','hi',True)]:
        def tail(i):
            return Fraction(table[str(i)]['strict_tail_'+side])
        simple = total('chernoff_'+suffix)
        exact = total('exact_'+suffix)
        hybrid = exact + tail(L)
        values = dict(walk=tail(0), short_chernoff=simple, short_exact=exact,
                      strict_tail=tail(L), hybrid=hybrid, optimal=min(Fraction(1,2),hybrid),
                      tail_at_d_plus_4=tail(d+4), tail_before_crossing=tail(first-1),
                      tail_at_crossing=tail(first))
        result[side] = {key:endpoint(value,up) for key,value in values.items()}
    assert Fraction(result['upper']['hybrid']) < Fraction(result['lower']['walk'])
    assert Fraction(result['lower']['tail_before_crossing']) >= Fraction(1,2)
    assert Fraction(result['upper']['tail_at_crossing']) < Fraction(1,2)
    return result


def calculate(args):
    inputs, config = args
    row = next(config_rows(inputs, [config]))
    return combine(row, short_sums(row, layout(row)[2]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs', type=Path, default=HERE/'inputs')
    ap.add_argument('--jobs', type=int, default=1)
    group = ap.add_mutually_exclusive_group()
    group.add_argument('--out', type=Path, default=HERE/'results'/'willow_short_cycles.json')
    group.add_argument('--verify', type=Path)
    opt = ap.parse_args()
    if not __debug__ or opt.jobs < 1:
        ap.error('Enable assertions and supply a positive worker count.')
    configs = verify_inputs(opt.inputs, HERE/'willow_source_manifest.json')
    tasks = [(opt.inputs, path) for path in configs]
    if opt.jobs == 1:
        records = list(map(calculate,tasks))
    else:
        with ProcessPoolExecutor(max_workers=opt.jobs) as pool:
            records = list(pool.map(calculate,tasks))
    output = dict(scale='1', walk_budget=BUDGET, integer_units=UNIT, records=records)
    if opt.verify:
        if output != json.loads(opt.verify.read_text(encoding='utf8')):
            raise SystemExit('Nominal certificate mismatch')
        print('Verified six nominal short-cycle sums and strict tails.')
    else:
        opt.out.parent.mkdir(parents=True,exist_ok=True)
        opt.out.write_text(json.dumps(output,indent=2)+'\n', encoding='utf8')


if __name__ == '__main__':
    main()
