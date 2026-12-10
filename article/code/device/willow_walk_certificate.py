"""Outward bounds on the Willow nonbacktracking sum by path length.

The archived grouped SI1000 probabilities at unit scale are rational. All
certificate checks and recurrences use fixed-point integers. A floating-point
sparse solve only proposes the two vectors used to bound the infinite series.
"""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import spsolve

from run_willow import config_rows, verify_inputs


HERE = Path(__file__).resolve().parent
DECIMAL_PLACES = 20
SCALE = 10**DECIMAL_PLACES


def independent_group_probabilities(group_members, probabilities):
    """Compute the projected XOR rates from the exact archived decimals."""
    factors = [1 - 2 * Fraction(p) for p in probabilities]
    if any(not 0 <= factor <= 1 for factor in factors):
        raise ValueError('The archived probabilities must be on the low-fault branch')
    return [(1 - math.prod((factors[index] for index in group), start=Fraction(1))) / 2
            for group in group_members]


def _ceil_div(numerator, denominator):
    return -(-numerator // denominator)


def _weight_interval(probability):
    """Enclose 2 sqrt(u(1-u)) using an integer square root."""
    probability = Fraction(probability)
    if not 0 <= probability <= Fraction(1, 2):
        raise ValueError('Use clipped group probabilities in [0, 1/2]')
    num, den = probability.numerator, probability.denominator
    radicand = 4 * num * (den - num) * SCALE**2
    root = math.isqrt(radicand // den**2)
    return root, root + (root**2 * den**2 != radicand)


def _decimal(units):
    integer, fractional = divmod(units, SCALE)
    return f'{integer}.{fractional:0{DECIMAL_PLACES}d}'


def _dot(left, right):
    return sum(a * b for a, b in zip(left, right))


class _FixedWalk:
    def __init__(self, graph, beta, *, upper):
        self.graph = graph
        self.beta = beta
        self.upper = upper
        self.starts = graph.starts.tolist()
        self.ends = graph.ends.tolist()
        self.size = max((v for endpoints, _ in graph.signatures for v in endpoints),
                        default=-1) + 1
        self.arc_beta = [beta[edge] for edge in graph.edge_of_arc]
        left = [0] * self.size
        right = [0] * self.size
        for vertex, edge in graph.left:
            left[vertex] += beta[edge]
        for vertex, edge in graph.right:
            right[vertex] += beta[edge]
        self.length_one = sum(beta[edge] for edge in graph.direct)
        self.length_two = self._round(_dot(left, right))
        self.left = [self._round(left[start] * weight)
                     for start, weight in zip(self.starts, self.arc_beta)]
        self.right = [right[end] for end in self.ends]

    def _round(self, numerator):
        if self.upper:
            return _ceil_div(numerator, SCALE)
        return numerator // SCALE

    def weighted_successors(self, values):
        """Return the exact unrounded integer numerator for each row."""
        edge_products = [beta * value for beta, value in zip(self.arc_beta, values)]
        outgoing = [0] * self.size
        for start, product in zip(self.starts, edge_products):
            outgoing[start] += product
        return [outgoing[end] - edge_products[arc ^ 1]
                for arc, end in enumerate(self.ends)]

    def advance(self, values):
        return [self._round(x) for x in self.weighted_successors(values)]

    def weighted_total(self, values):
        return self._round(_dot(self.left, values))

    def recurrence_witness(self):
        """Propose, then exactly verify, a subsolution or supersolution."""
        if not self.graph.arcs:
            return [], 0

        matrix = self.graph.matrix(np.asarray(self.beta, dtype=float) / float(SCALE))
        system = eye(self.graph.arcs, format='csr') - matrix
        rhs = np.asarray(self.right, dtype=float) / float(SCALE)
        direction = 1 if self.upper else -1
        for slack in (1e-10, 1e-9, 1e-8, 1e-7, 1e-6):
            candidate = spsolve(system, rhs + direction * slack)
            if not np.all(np.isfinite(candidate)):
                break
            rounding = math.ceil if self.upper else math.floor
            vector = [max(0, rounding(float(value) * SCALE)) for value in candidate]
            products = self.weighted_successors(vector)
            residuals = [SCALE * (value - target) - product
                         for value, target, product in zip(vector, self.right, products)]
            if self.upper and min(residuals) >= SCALE:
                # This upper witness is positive and gives an induced norm < 1.
                contraction = max(_ceil_div(product, value)
                                  for product, value in zip(products, vector))
                if contraction < SCALE:
                    return vector, contraction
            if not self.upper and max(residuals) <= 0:
                return vector, 0
        raise ValueError('The sparse solve did not furnish a verified series witness')

    def survey(self, max_cutoff):
        solution, contraction = self.recurrence_witness()
        tail_two = self.weighted_total(solution)
        tail_one = self.length_two + tail_two
        lengths = [0, self.length_one, self.length_two]
        tails = [self.length_one + tail_one, tail_one, tail_two]
        exact_length_state = self.right
        for _ in range(3, max_cutoff + 1):
            lengths.append(self.weighted_total(exact_length_state))
            exact_length_state = self.advance(exact_length_state)
            solution = self.advance(solution)
            tails.append(self.weighted_total(solution))
        return lengths, tails, contraction


def walk_enclosures(graph, probabilities, max_cutoff=124):
    """Return interval endpoints for each length, prefix, and strict tail.

    With a first-arc vector a, terminal vector b and transition matrix T, the
    length-j mass for j >= 3 is a^T T^(j-3) b and the strict tail at cutoff
    L >= 2 is a^T T^(L-2) h, where h = sum_{k>=0} T^k b. An integer-checked
    positive supersolution to h >= b + T h proves contraction and bounds h.
    The accompanying subsolution bounds h from below by the same contraction.
    Repeated outward multiplication preserves both bounds at each cutoff.
    """
    if max_cutoff < 0:
        raise ValueError('The maximum cutoff must be nonnegative')
    if len(probabilities) != len(graph.signatures):
        raise ValueError('One probability is required for each projected edge')
    beta = [_weight_interval(p) for p in probabilities]
    lower = _FixedWalk(graph, [value[0] for value in beta], upper=False)
    upper = _FixedWalk(graph, [value[1] for value in beta], upper=True)
    length_lower, tail_lower, _ = lower.survey(max_cutoff)
    length_upper, tail_upper, contraction = upper.survey(max_cutoff)
    by_cutoff = {}
    prefix_lower = prefix_upper = 0
    first_cutoff = next((i for i in range(max_cutoff + 1) if 2 * tail_upper[i] < SCALE), None)
    first_verified = first_cutoff is not None and (
        first_cutoff == 0 or 2 * tail_lower[first_cutoff - 1] >= SCALE)
    for i in range(max_cutoff + 1):
        prefix_lower += length_lower[i]
        prefix_upper += length_upper[i]
        by_cutoff[str(i)] = {
            'length_lower': _decimal(length_lower[i]),
            'length_upper': _decimal(length_upper[i]),
            'prefix_lower': _decimal(prefix_lower),
            'prefix_upper': _decimal(prefix_upper),
            'strict_tail_lower': _decimal(tail_lower[i]),
            'strict_tail_upper': _decimal(tail_upper[i]),
        }
    return {
        'integer_scale': SCALE,
        'contraction_upper': _decimal(contraction),
        'first_cutoff_tail_below_half': first_cutoff,
        'first_cutoff_is_minimal': first_verified,
        'by_cutoff': by_cutoff,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=HERE / 'inputs')
    parser.add_argument('--pinned-manifest', type=Path, default=HERE / 'willow_source_manifest.json')
    parser.add_argument('--out', type=Path, default=HERE / 'results' / 'willow_walk_certificate.json')
    parser.add_argument('--max-cutoff', type=int, default=124)
    args = parser.parse_args()

    configs = verify_inputs(args.inputs, args.pinned_manifest)
    records = []
    for row in config_rows(args.inputs, configs):
        probabilities = independent_group_probabilities(row['group_members'], row['probabilities'])
        certificate = walk_enclosures(row['graph'], probabilities, args.max_cutoff)
        records.append({'config': row['path'], **certificate})
        print(f"{row['path']} completed", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({'scale': '1', 'records': records}, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
