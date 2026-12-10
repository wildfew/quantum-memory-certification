"""Plot the nominal walk bounds, matched decoders and preparation-tagged D56 counts."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter


def plot(records, comparison, validation, blocks, destination):
    colors = {3: '#295b88', 5: '#a15023', 7: '#27735f'}
    fig = plt.figure(figsize=(10.8, 7.1), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=(1.18, 1))
    walk, errors, prep = (fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]),
                          fig.add_subplot(grid[1, :]))
    for ax, title in [(walk, '(a)  Independent SI1000 model'),
                      (errors, '(b)  Matched decoder comparisons'),
                      (prep, '(c)  Detector 56 by initialization   ·   distance 7, Z basis, 30 rounds')]:
        ax.set_title(title, loc='left', fontsize=11, fontweight='bold', pad=8)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.tick_params(labelsize=9)
    for r in records:
        coordinates = [(float(x), y['risk_upper']) for x, y in r['independent_scale'].items()]
        for threshold, bracket in r['scale_crossing_brackets'].items():
            x = (bracket['strictly_below'] + bracket['at_or_above'])/2
            coordinates.append((x, float(threshold)))
        # Zero risk at scale zero is outside the logarithmic axis.
        xs, ys = zip(*sorted((x, y) for x, y in coordinates if y > 0))
        walk.plot(xs, ys, color=colors[r['distance']], ls='-' if r['basis']=='X' else '--', lw=1.8)
    walk.set(xlabel=r'Scale of archived mechanism rates, $\xi$', ylabel='Optimal single-basis error bound',
             xlim=(0, 1.02), ylim=(5e-5, .73), yscale='log')
    for y in (.1, .5):
        walk.axhline(y, color='0.65', ls=':', lw=1, zorder=0)
    handles = [Line2D([], [], color=c, label=f'$d={d}$') for d, c in colors.items()]
    handles.extend(Line2D([], [], color='0.22', ls=style, label=label)
                   for style, label in [('-', '$X$ basis'), ('--', '$Z$ basis')])
    walk.legend(handles=handles, loc='lower right', ncol=2, frameon=False, fontsize=8)

    count = len(comparison)
    sim_rates = [r['sim_greedy_misses']/r['sim_shots'] for r in comparison]
    errors.errorbar([i-.27 for i in range(count)], sim_rates,
                    yerr=[[0]*count, [r['sim_upper_95']-p for r,p in zip(comparison,sim_rates)]],
                    fmt='o', color='#315c8e', capsize=3, ms=5, label='Greedy · SI1000', ls='none')
    for offset, decoder, label, color, marker in [
            (-.09, 'projected_greedy', 'Greedy · Willow', '#ad5521', 's'),
            (.09, 'projected_matching', 'Matching · Willow', '#785390', 'D'),
            (.27, 'archived_harmony', 'Harmony · Willow', '#27735f', '^')]:
        pools = [r['by_decoder'][decoder]['pooled'] for r in validation]
        rates = [p['misses']/p['shots'] for p in pools]
        gaps = [float(p['upper_fraction'])-rate for p,rate in zip(pools,rates)]
        errors.errorbar([i+offset for i in range(count)], rates, yerr=[[0]*count,gaps],
                        fmt=marker, color=color, capsize=3, ms=5, label=label, ls='none')
    errors.set(xticks=range(count), xticklabels=[f"{r['distance']}{r['basis']}" for r in comparison],
               xlabel='Distance and memory basis', ylabel='Decoder misses per shot', ylim=(0, .52))
    errors.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    errors.grid(axis='y', color='0.9', linewidth=.6)
    errors.legend(loc='upper left', ncol=2, frameon=False, fontsize=8, columnspacing=1,
                  borderaxespad=.35, labelspacing=.3)
    for equal, marker, color, label in [(1, 'o', '#83466b', 'Bits 28 and 35 equal'),
                                        (0, 'D', '#30646e', 'Bits 28 and 35 unequal')]:
        rows = [b for b in blocks if int(b['rounds'])==30 and int(b['bits_28_35_equal'])==equal]
        x = [int(b['block']) for b in rows]
        y = [int(b['d56_fires'])/int(b['shots']) for b in rows]
        prep.plot(x, y, marker=marker, color=color, ls='none', ms=7, label=label)
    prep.axhline(.5, color='0.4', linestyle=':', lw=1.2)
    prep.set(xlabel='Preparation block in archive order (5,000 shots each)', ylabel='Fraction with D56 firing',
             xticks=range(1,11), xlim=(.5,10.5), ylim=(0,1), yticks=[0,.25,.5,.75,1])
    prep.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    prep.legend(loc='upper right', frameon=False, fontsize=9)
    fig.savefig(destination, dpi=220, facecolor='white')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path, help='Nominal scale sweep, willow_v8_results.json')
    parser.add_argument('destination', type=Path)
    args = parser.parse_args()
    folder = args.results.parent
    records = json.loads(args.results.read_text())['records']
    comparison = json.loads((folder/'willow_comparison.json').read_text())['records']
    validation = json.loads((folder/'willow_label_bounds.json').read_text())['records']
    order = [(r['distance'], r['basis']) for r in records]
    if any(order != [(r['distance'], r['basis']) for r in dataset]
           for dataset in (comparison, validation)):
        raise ValueError('Configuration order or coverage differs between result files')
    with (folder/'willow_d56_blocks.csv').open(encoding='utf8', newline='') as f:
        blocks = list(csv.DictReader(f))
    plot(records, comparison, validation, blocks, args.destination)


if __name__ == '__main__':
    main()
