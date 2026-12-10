"""Exact union of length-three half-weight events in a fixed comparison product law."""

from fractions import Fraction
from itertools import product
from math import prod


def shortest_union(routes, caps):
    """Eliminate each private middle bit, then sum the shared boundary bits."""
    boundary = {edge for left, _, right in routes for edge in (left, right)}
    middle = [b for _, b, _ in routes]
    if len(set(middle)) != len(routes) or not boundary.isdisjoint(middle):
        raise ValueError("The paths must have distinct, private middle edges")
    ratios = [q.as_integer_ratio() for q in caps]
    weights = [(d-n, n) for n, d in ratios]
    factors = [((b,), {(0,): weights[b][0], (1,): weights[b][1]}) for b in sorted(boundary)]
    denominator = prod(ratios[i][1] for i in boundary | set(middle))
    for left, mid, right in routes:
        table = {}
        for x, y in product((0, 1), repeat=2):
            safe_mass = 0
            for z in (0, 1):
                mass = weights[left][x] * weights[mid][z] * weights[right][y]
                complement = weights[left][1-x] * weights[mid][1-z] * weights[right][1-y]
                if mass > complement:  # The half-weight event includes ties.
                    safe_mass += weights[mid][z]
            table[x, y] = safe_mass
        factors.append(((left, right), table))
    while boundary:
        def neighbors(variable):
            return {i for scope, _ in factors if variable in scope for i in scope}
        variable = min(boundary, key=lambda v: (len(neighbors(v)), v))
        remaining = tuple(sorted(neighbors(variable) - {variable}))
        affected = [(s, t) for s, t in factors if variable in s]
        factors = [(s, t) for s, t in factors if variable not in s]
        table = {}
        for assignment in product((0, 1), repeat=len(remaining)):
            values = dict(zip(remaining, assignment))
            weight = 0
            for bit in (0, 1):
                values[variable] = bit
                weight += prod(t[tuple(values[v] for v in s)] for s, t in affected)
            table[assignment] = weight
        factors.append((remaining, table))
        boundary.remove(variable)
    return 1 - Fraction(prod(t[()] for _, t in factors), denominator)
