"""Finite checks of slab gluing, planar crossing duality and moment compensation."""

from collections import deque
from fractions import Fraction
from itertools import combinations, product
from math import prod
from random import Random


def steps(dimension, diagonal):
    return [step for step in product((-1, 0, 1), repeat=dimension)
            if any(step) and (diagonal or sum(map(abs, step)) == 1)]


def neighbour(vertex, step, lengths, periodic):
    point = tuple((value + delta) % length if wraps else value + delta
                  for value, delta, length, wraps in zip(vertex, step, lengths, periodic))
    if all(0 <= value < length for value, length in zip(point, lengths)):
        return point
    return None


def crossing(sites, lengths, normal, periodic, diagonal):
    reached = {point for point in sites if point[normal] == 0}
    queue = deque(reached)
    moves = steps(len(lengths), diagonal)
    while queue:
        point = queue.popleft()
        if point[normal] == lengths[normal] - 1:
            return True
        for move in moves:
            adjacent = neighbour(point, move, lengths, periodic)
            if adjacent in sites and adjacent not in reached:
                reached.add(adjacent)
                queue.append(adjacent)
    return False


def intervals(widths):
    result = []
    start = 0
    for width in widths:
        result.append(tuple(range(start, start + width)))
        start += width
    return result


def all_tiles(parts, periodic):
    for normal in range(len(parts)):
        covers = []
        for axis, axis_parts in enumerate(parts):
            if axis == normal or len(axis_parts) == 1:
                covers.append(axis_parts)
            else:
                n = len(axis_parts)
                covers.append([axis_parts[i] + axis_parts[(i + 1) % n]
                               for i in range(n if periodic[axis] else n - 1)])
        for box in product(*covers):
            yield normal, box


def shortest_traversal(path, parts):
    best = None
    for axis, axis_parts in enumerate(parts):
        for interval in axis_parts:
            endpoints = (interval[0], interval[-1])
            for first, vertex in enumerate(path):
                start = vertex[axis]
                if start not in endpoints:
                    continue
                target = endpoints[1] if start == endpoints[0] else endpoints[0]
                for last in range(first, len(path)):
                    position = path[last][axis]
                    if position not in interval:
                        break
                    if position == target:
                        candidate = (last - first, axis, first, last)
                        if best is None or candidate < best:
                            best = candidate
                        break
    return best


def check_gluing(rank, periodic_tangents):
    rng = Random(20261205 + rank)
    tangential_widths = ((3, 5, 4, 3), (4, 6, 3, 3))[:rank]
    widths = tangential_widths + ((3,),)
    parts = [intervals(axis_widths) for axis_widths in widths]
    lengths = tuple(map(sum, widths))
    periodic = (periodic_tangents,) * rank + (False,)
    normal = rank
    vertices = set(product(*(range(length) for length in lengths)))
    assert crossing(vertices, lengths, normal, periodic, diagonal=True)
    tiles = list(all_tiles(parts, periodic))

    tangential_moves = [step + (0,) for step in steps(rank, diagonal=True)]
    selected_axes = set()
    for _ in range(100):
        tangent = tuple(rng.randrange(length) for length in lengths[:-1])
        path = [tangent + (0,)]
        for z in range(lengths[-1]):
            for _ in range(25):
                adjacent = neighbour(path[-1], rng.choice(tangential_moves), lengths, periodic)
                if adjacent is not None:
                    path.append(adjacent)
            if z < lengths[-1] - 1:
                path.append(path[-1][:-1] + (z + 1,))
        _, axis, first, last = shortest_traversal(path, parts)
        selected_axes.add(axis)
        selected = path[first:last + 1]
        assert any(tile_axis == axis and
                   all(all(coord in interval for coord, interval in zip(point, box))
                       for point in selected) for tile_axis, box in tiles)
    assert selected_axes - {normal}

    for trial in range(12):
        openings = set()
        for axis, box in tiles:
            offset = rng.randrange(3 if trial % 2 else 2)
            for point in product(*box):
                if trial % 2:
                    if point[axis] == box[axis][offset]:
                        openings.add(point)
                else:
                    # Two consecutive layers at height changes of at most one block diagonal steps.
                    parity = sum(point[i] for i in range(rank + 1) if i != axis) % 2
                    height = offset + parity
                    if point[axis] in box[axis][height:height + 2]:
                        openings.add(point)
        assert not crossing(vertices - openings, lengths, normal, periodic, diagonal=True)


def check_planar_duality():
    for lengths in ((1, 3), (2, 2), (3, 3), (4, 3)):
        points = tuple(product(*(range(length) for length in lengths)))
        for states in product((False, True), repeat=len(points)):
            open_sites = {point for point, state in zip(points, states) if state}
            closed_sites = set(points) - open_sites
            open_crosses = crossing(open_sites, lengths, 0, (False, False), diagonal=False)
            closed_crosses = crossing(closed_sites, lengths, 1, (False, False), diagonal=True)
            assert open_crosses != closed_crosses


def check_moment_compensation():
    # A two-site tile with an open vertex in every sample and product marginals of order one.
    b = Fraction(1, 2)
    g = {(0, 1): Fraction(1, 2), (1, 0): Fraction(1, 2)}
    m = 3
    support = (0, 1)
    bias = sum(prob * prod((word[i] - b) / b for i in support)
               for word, prob in g.items())
    h = {}
    for word in product((0, 1), repeat=2):
        correction = -bias / (m - 1) * prod((word[i] - b) / (1 - b) for i in support)
        assert 1 + correction >= 0
        h[word] = Fraction(1, 4) * (1 + correction)
    assert sum(h.values()) == 1

    stack = {}
    for good in range(m):
        for slabs in product(h, repeat=m):
            probability = prod((g if index == good else h).get(word, 0)
                               for index, word in enumerate(slabs)) / m
            flat = tuple(site for slab in slabs for site in slab)
            stack[flat] = stack.get(flat, 0) + probability
    for order in range(1, 4):
        for query in combinations(range(2 * m), order):
            assert sum(probability for word, probability in stack.items()
                       if all(word[index] for index in query)) == b ** order


if __name__ == "__main__":
    for rank in (1, 2):
        for periodic in (False, True):
            check_gluing(rank, periodic)
    check_planar_duality()
    check_moment_compensation()
    print("Shortest slab traversals, periodic tile gluing, planar duality and rational compensation passed.")
