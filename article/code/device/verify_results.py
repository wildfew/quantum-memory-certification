"""Cross-check boundary handling and nominal resolvents by direct sparse solve."""

import argparse
from decimal import Decimal
import json
from pathlib import Path

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import spsolve

from run_willow import HERE, config_rows
from willow_paths import BoundaryGraph, independent_weights, verify_inputs, zero_weight_logical


def verify_boundary_examples():
    signs = [((0,), 0), ((0, 1), 1), ((1,), 0)]
    edge_weights = np.array([0.2, 0.3, 0.4])
    graph = BoundaryGraph(signs)
    assert graph.phi == {0: 0, 1: 1}
    result = graph.evaluate(edge_weights, edge_weights)
    assert result['prefix_lower'] <= 0.024 <= result['resolvent_upper']
    assert zero_weight_logical(signs, [True, True, True])
    assert not zero_weight_logical(signs, [True, True, False])

    signs = [((), 1), ((0,), 0), ((0,), 1)]
    result = BoundaryGraph(signs).evaluate(edge_weights, edge_weights)
    assert result['prefix_lower'] <= 0.32 <= result['resolvent_upper']


def verify_nominal(data, inputs, pinned_manifest):
    configs = verify_inputs(inputs, pinned_manifest)
    records = data['records']
    assert [record['config'] for record in records] == configs
    assert [(record['distance'], record['basis']) for record in records] == [
        (distance, basis) for distance in (3, 5, 7) for basis in ('X', 'Z')]
    for model, record in zip(config_rows(inputs, configs), records):
        graph = model['graph']
        lower, upper = independent_weights(model['group_members'], model['probabilities'], Decimal(1))
        beta = (lower + upper) / 2
        left, right, direct = graph.boundary_sums(beta)
        matrix = graph.matrix(beta)
        direct_solve = direct + left @ spsolve(eye(graph.arcs, format='csc') - matrix.tocsc(), right)
        results = record['independent_scale']['1']['full_resolvent']
        assert results['prefix_lower'] <= direct_solve <= results['resolvent_upper']
        assert record['independent_scale']['1']['shortest_paths']['distance'] == record['distance']
        assert record['invisible_logical_groups'] == 0 and record['gauge_nonzero_vertices'] == 0
        blocks = record['heldout_blocks']
        assert [block['start_zero_index'] for block in blocks] == list(range(25000, 50000, 5000))
        assert sum(block['harmony_failures'] for block in blocks) == record['heldout_harmony_failures']
        for block in blocks:
            assert set(block['by_interaction']) == {'0', '0.1', '0.7'}
            for result in block['by_interaction'].values():
                assert 0 <= result['risk_upper'] <= 0.5
        print(f"{record['config']}: nominal direct solve {direct_solve:.9f}")
    assert sum(5 * record['parities'] for record in records) == data['heldout_parity_block_tests']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path)
    parser.add_argument('--inputs', type=Path, default=HERE / 'inputs')
    parser.add_argument('--pinned-manifest', type=Path)
    args = parser.parse_args()
    verify_boundary_examples()
    verify_nominal(json.loads(args.results.read_text(encoding='utf-8')), args.inputs, args.pinned_manifest)


if __name__ == '__main__':
    main()
