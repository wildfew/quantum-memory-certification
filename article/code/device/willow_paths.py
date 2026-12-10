"""Sound boundary-path envelopes for flat, one-observable DEM dictionaries."""

from collections import defaultdict, deque
from dataclasses import dataclass
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


DECODER = 'harmony_decoder_with_si1000_prior'
ERROR = re.compile(r'error\(([^)]+)\)\s+(.+)')
DETECTOR = re.compile(r'detector\(([^)]+)\)\s+D(\d+)')
# Standard floating-point error bound for <=64 positive products and additions,
# with extra room for directed rounding and enclosures of input coefficients.
ROUND = 2.0**-44
TINY = 1e-290


def verify_inputs(inputs, pinned_manifest=None):
    manifest = json.loads((inputs / 'source_manifest.json').read_text(encoding='utf-8'))
    if pinned_manifest is not None:
        pinned = json.loads(pinned_manifest.read_text(encoding='utf-8'))
        if manifest != pinned:
            raise ValueError('The archive manifest differs from the pinned input manifest')
    for relative, info in manifest['members'].items():
        data = (inputs / relative).read_bytes()
        if len(data) != info['bytes'] or hashlib.sha256(data).hexdigest() != info['sha256']:
            raise ValueError(f'Archived input differs from the manifest: {relative}')
    return sorted({str(Path(member).parent.as_posix()) for member in manifest['members']
                   if member.endswith('/metadata.json')})


def read_dem(path):
    coordinates = {}
    columns = []
    probabilities = []
    for raw_line in path.read_text(encoding='utf-8').splitlines():
        line = raw_line.partition('#')[0].strip()
        if not line:
            continue
        match = ERROR.fullmatch(line)
        if match:
            probability = Decimal(match[1])
            if not 0 <= probability <= Decimal('0.5'):
                raise ValueError('The independent comparison uses the low-fault branch')
            support = set()
            logical = 0
            for target in match[2].split():
                if target == '^':
                    continue
                if target == 'L0':
                    logical ^= 1
                elif target.startswith('D'):
                    support.symmetric_difference_update({int(target[1:])})
                else:
                    raise ValueError(f'Unsupported DEM target: {target}')
            probabilities.append(probability)
            columns.append((tuple(sorted(support)), logical))
            continue
        match = DETECTOR.fullmatch(line)
        if not match:
            raise ValueError(f'Expected a flat, one-observable DEM, found {line!r}')
        coordinates[int(match[2])] = tuple(Decimal(value) for value in match[1].split(','))
    if set(coordinates) != set(range(len(coordinates))):
        raise ValueError('Expected consecutive detector coordinates')
    return [coordinates[index] for index in range(len(coordinates))], columns, probabilities


def projection(coordinates, basis, rounds, *, terminal_only=False):
    return {index for index, coordinate in enumerate(coordinates)
            if coordinate[2] == rounds or (not terminal_only and
                                           int(coordinate[0]) % 2 == (basis == 'X'))}


def group_columns(columns, retained):
    signatures = defaultdict(list)
    invisible = 0
    for index, (support, logical) in enumerate(columns):
        endpoints = tuple(vertex for vertex in support if vertex in retained)
        if len(endpoints) > 2:
            raise ValueError(f'Mechanism {index} has {len(endpoints)} projected endpoints')
        if endpoints or logical:
            signatures[endpoints, logical].append(index)
        else:
            invisible += 1
    signatures = dict(sorted(signatures.items()))
    return list(signatures), list(signatures.values()), invisible


def gauge_labels(signatures):
    """Solve L(uv) = phi(u) XOR phi(v) on interior edges, if possible."""
    interior = defaultdict(list)
    for endpoints, label in signatures:
        if len(endpoints) == 2:
            a, b = endpoints
            interior[a].append((b, label))
            interior[b].append((a, label))
    phi = {}
    for a in interior:
        if a in phi:
            continue
        phi[a] = 0
        todo = deque([a])
        while todo:
            a = todo.popleft()
            for b, label in interior[a]:
                required = phi[a] ^ label
                if b in phi and phi[b] != required:
                    return None
                if b not in phi:
                    phi[b] = required
                    todo.append(b)
    return phi


def zero_weight_logical(signatures, unit_weights):
    boundary = -1
    zero_signatures = []
    for (endpoints, label), unit in zip(signatures, unit_weights):
        if not unit:
            continue
        if not endpoints and label:
            return True
        if len(endpoints) == 1:
            endpoints = (boundary, endpoints[0])
        zero_signatures.append((endpoints, label))
    return gauge_labels(zero_signatures) is None


def beta_enclosure(lower, upper):
    """Enclose beta=2 sqrt(u(1-u)) at given decimal probability bounds."""
    with localcontext() as context:
        context.prec = 55
        tolerance = Decimal('1e-48')
        lower = max(Decimal(0), min(Decimal('0.5'), lower))
        upper = max(lower, min(Decimal('0.5'), upper))
        low_beta = 2 * (lower * (1 - lower)).sqrt()
        high_beta = 2 * (upper * (1 - upper)).sqrt()
        return (max(0.0, math.nextafter(float(low_beta - tolerance), -math.inf)),
                min(1.0, math.nextafter(float(high_beta + tolerance), math.inf)))


def independent_weights(group_members, probabilities, scale):
    """XOR independent Bernoulli bits after linearly scaling the archived rates."""
    with localcontext() as context:
        context.prec = 55
        scaled = [scale * probability for probability in probabilities]
        if not all(0 <= probability <= Decimal('0.5') for probability in scaled):
            raise ValueError('Linear scaling leaves the assumed low-fault branch')
        result = []
        for group in group_members:
            product = math.prod(1 - 2 * scaled[index] for index in group)
            value = (1 - product) / 2
            tolerance = Decimal(len(group)) * Decimal('1e-49')
            result.append(beta_enclosure(value - tolerance, value + tolerance))
    return np.array(result, dtype=float).T


def round_down(values):
    return np.maximum(0, np.nextafter(values * (1 - ROUND) - TINY, -np.inf))


def round_up(values):
    return np.nextafter(values * (1 + ROUND) + TINY, np.inf)


@dataclass
class BoundaryGraph:
    signatures: list

    def __post_init__(self):
        phi = gauge_labels(self.signatures)
        if phi is None:
            raise ValueError('Interior logical cycle: the boundary-path reduction does not apply')
        self.direct = []
        self.phi = phi
        self.left = []
        self.right = []
        self.interior = defaultdict(list)
        starts = []
        ends = []
        edge_of_arc = []
        for edge, (endpoints, label) in enumerate(self.signatures):
            if not endpoints:
                if label:
                    self.direct.append(edge)
            elif len(endpoints) == 1:
                vertex = endpoints[0]
                (self.right if label ^ phi.get(vertex, 0) else self.left).append((vertex, edge))
            else:
                a, b = endpoints
                arc = len(starts)
                starts.extend((a, b))
                ends.extend((b, a))
                edge_of_arc.extend((edge, edge))
                self.interior[a].append(arc)
                self.interior[b].append(arc + 1)
        self.starts = np.array(starts, dtype=int)
        self.ends = np.array(ends, dtype=int)
        self.edge_of_arc = np.array(edge_of_arc, dtype=int)
        self.arcs = len(starts)
        self.transition_indexes = []
        self.transition_indptr = [0]
        for arc, end in enumerate(ends):
            self.transition_indexes.extend(index for index in self.interior[end]
                                           if index != (arc ^ 1))
            self.transition_indptr.append(len(self.transition_indexes))
        self.transition_indexes = np.array(self.transition_indexes, dtype=int)
        self.transition_indptr = np.array(self.transition_indptr, dtype=int)
        self.max_row = max(np.diff(self.transition_indptr), default=0)
        if self.max_row > 64:
            raise ValueError('Sparse row length exceeds fixed rounding allowance')
        adjacency = self.matrix(np.ones(len(self.signatures)))
        # Trim analysis of divergence to a strongly connected component accessible
        # from a left boundary entry and coaccessible to a right boundary exit.
        reverse = adjacency.transpose().tocsr()
        left_vertices = {vertex for vertex, _ in self.left}
        right_vertices = {vertex for vertex, _ in self.right}
        accessible = self.reachable(adjacency, np.isin(self.starts, list(left_vertices)))
        coaccessible = self.reachable(reverse, np.isin(self.ends, list(right_vertices)))
        count, components = connected_components(adjacency, directed=True, connection='strong')
        sizes = np.bincount(components[accessible & coaccessible], minlength=count)
        self.component = np.flatnonzero(components == sizes.argmax()) if sizes.any() else []

    @staticmethod
    def reachable(adjacency, start):
        seen = start.copy()
        todo = deque(np.flatnonzero(start))
        while todo:
            row = todo.popleft()
            for column in adjacency.indices[adjacency.indptr[row]:adjacency.indptr[row + 1]]:
                if not seen[column]:
                    seen[column] = True
                    todo.append(column)
        return seen

    def matrix(self, beta):
        weights = beta[self.edge_of_arc[self.transition_indexes]]
        return csr_matrix((weights, self.transition_indexes, self.transition_indptr),
                          shape=(self.arcs, self.arcs))

    def boundary_sums(self, beta):
        size = max((vertex for endpoints, _ in self.signatures for vertex in endpoints),
                   default=-1) + 1
        left = np.zeros(size)
        right = np.zeros(size)
        for vertex, edge in self.left:
            left[vertex] += beta[edge]
        for vertex, edge in self.right:
            right[vertex] += beta[edge]
        direct = math.fsum(float(beta[edge]) for edge in self.direct)
        no_interior = math.fsum(left * right) + direct
        return left[self.starts] * beta[self.edge_of_arc], right[self.ends], no_interior

    def shortest_paths(self, beta, extra_length=0, limit=5_000_000):
        """Enumerate simple boundary-to-boundary paths at the smallest lengths."""
        distance = {vertex: 1 for vertex, _ in self.right}
        todo = deque(distance)
        while todo:
            current = todo.popleft()
            for arc in self.interior[current]:
                other = self.ends[arc]
                if other not in distance:
                    distance[other] = distance[current] + 1
                    todo.append(other)
        d = min((distance.get(vertex, math.inf) + 1 for vertex, _ in self.left),
                default=math.inf)
        if self.direct:
            d = 1
        if not math.isfinite(d):
            return {'distance': None, 'count': 0, 'sum_lower': 0.0}
        right = defaultdict(list)
        for vertex, edge in self.right:
            right[vertex].append(edge)
        seen = set()
        products = [beta[edge] for edge in self.direct]
        path = []
        largest = (max(products, default=-1), list(self.direct[:1]))

        def visit(vertex, product, remaining):
            nonlocal largest
            if remaining >= 1:
                for edge in right[vertex]:
                    contribution = product * beta[edge]
                    if len(products) >= limit:
                        raise ValueError('Short path enumeration exceeded its resource limit')
                    products.append(contribution)
                    if contribution > largest[0]:
                        largest = (contribution, path + [edge])
            for arc in self.interior[vertex]:
                target = self.ends[arc]
                if target not in seen and distance.get(target, math.inf) <= remaining - 1:
                    edge = self.edge_of_arc[arc]
                    seen.add(target)
                    path.append(edge)
                    visit(target, product * beta[edge], remaining - 1)
                    path.pop()
                    seen.remove(target)

        for vertex, edge in self.left:
            if distance.get(vertex, math.inf) <= d + extra_length - 1:
                path[:] = [edge]
                seen.add(vertex)
                visit(vertex, beta[edge], d + extra_length - 1)
                seen.remove(vertex)
        return {'distance': d, 'count': len(products),
                'sum_lower': float(round_down(math.fsum(products))),
                'largest_path_product_lower': float(round_down(max(0, largest[0]))),
                'largest_path_edges': [int(edge) for edge in largest[1]]}

    def evaluate(self, lower, upper, *, stop_at=0.5):
        """Bracket the nonbacktracking sum using a positive-vector tail certificate."""
        left, right, prefix = self.boundary_sums(upper)
        left_lo, right_lo, prefix_lo = self.boundary_sums(lower)
        prefix_lo = float(round_down(prefix_lo))
        prefix = float(round_up(prefix))
        if not self.arcs:
            return {'resolvent_upper': prefix, 'risk_upper': min(0.5, prefix),
                    'prefix_lower': prefix_lo, 'contraction_upper': 0.0, 'steps': 0}

        matrix = self.matrix(upper)
        matrix_lo = self.matrix(lower)
        rho_lower = 0.0
        if len(self.component):
            subgraph = matrix_lo[self.component][:, self.component]
            witness = np.ones(len(self.component))
            for _ in range(60):
                next_witness = subgraph @ witness
                rho_lower = max(rho_lower, float(np.min(round_down(
                    round_down(next_witness) / witness))))
                if not np.any(next_witness):
                    break
                witness = np.maximum(next_witness / next_witness.max(), 1e-250)

        witness = np.ones(self.arcs)
        for _ in range(110):
            witness = 1 + matrix @ witness
            if witness.max() > 1e45:
                break
        q = float(np.max(round_up(round_up(matrix @ witness) / witness)))
        x = round_up(right)
        x_lo = round_down(right_lo)
        # The positive starting vectors can contain zeros. Left/right are rounded
        # again below to include arithmetic used to combine boundary incidences.
        left = round_up(left)
        left_lo = round_down(left_lo)
        tail = math.inf
        steps = 0
        for steps in range(1, 513):
            prefix = float(round_up(prefix + round_up(math.fsum(left * x))))
            prefix_lo = float(round_down(prefix_lo + round_down(math.fsum(left_lo * x_lo))))
            x = round_up(matrix @ x)
            x_lo = round_down(matrix_lo @ x_lo)
            if q < 1:
                norm = float(np.max(round_up(x / witness)))
                total = float(round_up(math.fsum(left * witness)))
                gap = math.nextafter(1 - q, 0.0)
                tail = float(round_up(round_up(norm * total) / gap))
                if tail <= max(1e-14, prefix * 1e-9):
                    break
            if stop_at is not None and prefix_lo >= stop_at:
                break
        resolvent_upper = float(round_up(prefix + tail)) if q < 1 else None
        return {'resolvent_upper': resolvent_upper,
                'risk_upper': 0.5 if resolvent_upper is None else min(0.5, resolvent_upper),
                'prefix_lower': prefix_lo, 'prefix_upper': prefix,
                'tail_upper': tail if q < 1 else None, 'contraction_upper': q,
                'spectral_radius_lower': rho_lower, 'steps': steps}
