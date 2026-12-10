"""Check the cutset geometry, duality and local cleaning used in Theorem 2(b)."""

from collections import deque
from itertools import combinations, product
from random import Random


def shifted(anchor, axis, amount, length):
    result = list(anchor)
    result[axis] = (result[axis] + amount) % length
    return tuple(result)


def boundary(cells, length):
    result = set()
    for anchor, axes in cells:
        for axis in axes:
            face_axes = tuple(index for index in axes if index != axis)
            result.symmetric_difference_update({
                (anchor, face_axes), (shifted(anchor, axis, 1, length), face_axes)
            })
    return result


def embed(anchor, axes, ambient_dimension):
    return tuple(anchor[axes.index(axis)] if axis in axes else 0
                 for axis in range(ambient_dimension))


def flat_cycle(dimension, axes, length):
    return {(embed(anchor, axes, dimension), axes)
            for anchor in product(range(length), repeat=len(axes))}


def extract_cycle(length, width, open_cubes, axes, dimension):
    rank = len(axes)
    normal = rank - 1
    lower_layer = {tangent + (length - 1,)
                   for tangent in product(range(length), repeat=normal)}
    reached = set(lower_layer)
    queue = deque(lower_layer)
    while queue:
        cube = queue.popleft()
        for axis in range(rank):
            for direction in (-1, 1):
                neighbour = shifted(cube, axis, direction, length)
                if neighbour[normal] < width and neighbour not in reached and neighbour not in open_cubes:
                    reached.add(neighbour)
                    queue.append(neighbour)
    assert all(cube[normal] != width - 1 for cube in reached)

    cell_axes = tuple(sorted(axes))
    region = {(embed(cube, axes, dimension), cell_axes) for cube in reached}
    bottom = {(embed(cube, axes, dimension), axes[:-1]) for cube in lower_layer}
    interface = boundary(region, length) ^ bottom
    assert not boundary(interface, length)

    for anchor, face_axes in interface:
        missing_axis, = set(axes) - set(face_axes)
        adjacent = [anchor, shifted(anchor, missing_axis, -1, length)]
        assert any(tuple(cube[axis] for axis in axes) in open_cubes for cube in adjacent)

    for candidate_axes in combinations(range(dimension), normal):
        coefficient = sum(face_axes == candidate_axes and
                          all(anchor[axis] == 0 for axis in candidate_axes)
                          for anchor, face_axes in interface) % 2
        assert coefficient == (candidate_axes == axes[:-1])
    return interface


def dual_to_primal(cell, length):
    anchor, axes = cell
    primal_anchor = tuple((value + (axis in axes)) % length
                          for axis, value in enumerate(anchor))
    return primal_anchor, tuple(axis for axis in range(len(anchor)) if axis not in axes)


def doubled_center(cell, dual=False):
    anchor, axes = cell
    return tuple(2 * value + (axis in axes) + dual for axis, value in enumerate(anchor))


def close_centers(left, right, length, radius):
    return all(min((a - b) % (2 * length), (b - a) % (2 * length)) <= radius
               for a, b in zip(left, right))


def binary_span(masks):
    span = {0}
    for mask in masks:
        span |= {word ^ mask for word in span}
    return span


def check_cleaning(logical, checks, all_qubits, length, rng):
    logical_centers = [doubled_center(qubit) for qubit in logical]
    incident = {qubit: [] for qubit in all_qubits}
    k = 3
    for check, support in checks:
        center = doubled_center(check)
        assert all(close_centers(center, doubled_center(qubit), length, 1)
                   for qubit in support)
        if any(close_centers(center, other, length, 2 * k) for other in logical_centers):
            for qubit in support:
                incident[qubit].append(support)
    for _ in range(15):
        queried = rng.sample(all_qubits, k)
        queried[0] = rng.choice(sorted(logical - set(queried[1:])))
        masks = {sum((site in support) << index for index, site in enumerate(queried))
                 for qubit in queried for support in incident[qubit]}
        target = sum((qubit in logical) << index for index, qubit in enumerate(queried))
        assert target in binary_span(masks)


def check_code(dimension, p, length):
    rng = Random(20261205)
    orientations = list(combinations(range(dimension), p))
    all_anchors = list(product(range(length), repeat=dimension))
    all_qubits = list(product(all_anchors, orientations))
    primal_checks = [(cell, boundary({cell}, length)) for cell in
                     product(all_anchors, combinations(range(dimension), p + 1))]
    dual_checks = [(dual_to_primal(cell, length),
                    {dual_to_primal(face, length) for face in boundary({cell}, length)})
                   for cell in product(all_anchors, combinations(range(dimension), dimension - p + 1))]

    representatives = [[], []]
    for which, (checks, rank) in enumerate(((primal_checks, p), (dual_checks, dimension - p))):
        for directions in combinations(range(dimension), rank):
            normal = next(axis for axis in range(dimension) if axis not in directions)
            # Adjacent tangential heights differ by at most one across each periodic seam.
            opens = {tangent + (sum(tangent) % 2,)
                     for tangent in product(range(length), repeat=rank)}
            membrane = extract_cycle(length, 2, opens, directions + (normal,), dimension)
            if which:
                for cell in membrane:
                    dual_center = tuple(value % (2 * length) for value in doubled_center(cell, True))
                    assert doubled_center(dual_to_primal(cell, length)) == dual_center
                membrane = {dual_to_primal(cell, length) for cell in membrane}
            check_cleaning(membrane, checks, all_qubits, length, rng)
            representatives[which].append((directions, membrane))

    for primal_axes, primal in representatives[0]:
        for dual_axes, dual in representatives[1]:
            assert len(primal & dual) % 2 == (set(primal_axes).isdisjoint(dual_axes))
    for orient in orientations:
        dual_axes = tuple(axis for axis in range(dimension) if axis not in orient)
        primal = flat_cycle(dimension, orient, length)
        dual = {dual_to_primal(cell, length) for cell in flat_cycle(dimension, dual_axes, length)}
        assert len(primal & dual) == 1


def check_unequal_boxes():
    starts = [0, 6, 11, 17, 23]
    length = 29
    radius = 4
    boxes = [list(range(start, end)) for start, end in zip(starts, starts[1:] + [length])]

    def doubled_distance(left, right):
        return min((left - right) % (2 * length), (right - left) % (2 * length))

    for center in range(2 * length):
        influenced = [index for index, box in enumerate(boxes)
                      if any(doubled_distance(center, 2 * cube + 1) <= 2 * radius for cube in box)]
        assert len(influenced) <= 3


if __name__ == "__main__":
    for dimensions, qubit_rank in ((2, 1), (3, 1), (4, 2)):
        check_code(dimensions, qubit_rank, 5)
    check_unequal_boxes()
    print("Cubical cutset extraction, dual pairings, neighbourhood counts and local cleaning passed.")
