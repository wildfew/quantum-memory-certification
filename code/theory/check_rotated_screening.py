"""Finite checks for the rotated-patch geometry and local stabilizer screening."""

from collections import defaultdict, deque
from itertools import combinations
from random import Random


def bit_mask(sites, distance):
    return sum(1 << (row * distance + col) for row, col in sites)


def rotated_checks(distance):
    checks = {"X": [], "Z": []}
    for row in range(distance - 1):
        for col in range(distance - 1):
            corners = ((row, col), (row + 1, col), (row, col + 1), (row + 1, col + 1))
            axis = "X" if (row + col) % 2 == 0 else "Z"
            checks[axis].append(bit_mask(corners, distance))
    for index in range(distance - 1):
        row = 0 if index % 2 else distance - 1
        col = distance - 1 if index % 2 else 0
        checks["X"].append(bit_mask(((row, index), (row, index + 1)), distance))
        checks["Z"].append(bit_mask(((index, col), (index + 1, col)), distance))
    return checks


def coordinates(mask, distance):
    return tuple(divmod(index, distance) for index in range(distance**2) if mask >> index & 1)


def transverse_longitudinal(site, axis):
    row, col = site
    return (col, row) if axis == "X" else (row, col)


def orientation_strip(distance, axis):
    return [
        (row, col)
        for row in range(distance)
        for col in range(distance)
        if 0 < transverse_longitudinal((row, col), axis)[0] < distance - 1
    ]


def syndrome_incidence(checks, strip, distance, axis):
    opposing = checks["Z" if axis == "X" else "X"]
    incidence = {}
    for site in strip:
        mask = bit_mask((site,), distance)
        incident = [index for index, check in enumerate(opposing) if mask & check]
        longitudinal = transverse_longitudinal(site, axis)[1]
        if longitudinal in (0, distance - 1):
            incident.append(-1 if longitudinal == 0 else -2)
        assert len(incident) == 2
        incidence[site] = tuple(incident)
    return incidence


def syndrome_path(open_sites, incidence):
    adjacency = defaultdict(list)
    for site in open_sites:
        left, right = incidence[site]
        adjacency[left].append((right, site))
        adjacency[right].append((left, site))
    predecessors = {-1: None}
    pending = deque([-1])
    while pending:
        check = pending.popleft()
        for following, site in adjacency[check]:
            if following not in predecessors:
                predecessors[following] = (check, site)
                pending.append(following)
    if -2 not in predecessors:
        return ()
    path = []
    check = -2
    while check != -1:
        check, site = predecessors[check]
        path.append(site)
    return tuple(path)


def has_site_crossing(open_sites, distance, axis):
    pending = deque(site for site in open_sites if transverse_longitudinal(site, axis)[1] == 0)
    visited = set(pending)
    while pending:
        row, col = pending.popleft()
        if transverse_longitudinal((row, col), axis)[1] == distance - 1:
            return True
        for step_row, step_col in ((0, 1), (0, -1), (1, 0), (-1, 0)):
            neighbor = (row + step_row, col + step_col)
            if neighbor in open_sites and neighbor not in visited:
                visited.add(neighbor)
                pending.append(neighbor)
    return False


def in_span(vector, generators):
    basis = {}
    for generator in generators:
        while generator:
            leading_bit = generator.bit_length() - 1
            if leading_bit not in basis:
                basis[leading_bit] = generator
                break
            generator ^= basis[leading_bit]
    while vector:
        leading_bit = vector.bit_length() - 1
        if leading_bit not in basis:
            return False
        vector ^= basis[leading_bit]
    return True


def activated_generators(checks, path, distance, order):
    active = []
    for axis, generators in checks.items():
        for generator in generators:
            anchor_row, anchor_col = coordinates(generator, distance)[0]
            if any(max(abs(anchor_row - row), abs(anchor_col - col)) <= order for row, col in path):
                active.append((axis, generator))
    return active


def check_screening(path, axis, selected, active, distance):
    restriction = sum(1 << index for index in selected)
    offset = {"X": 0, "Z": distance**2}
    vector = (bit_mask(path, distance) & restriction) << offset[axis]
    vectors = ((check & restriction) << offset[check_axis] for check_axis, check in active)
    assert in_span(vector, vectors)


def main():
    neighbor_checks = 0
    straight_restriction_checks = 0
    crossing_path_checks = 0
    crossing_restriction_checks = 0
    rng = Random(1)
    crossing_rng = Random(2)
    for distance in (3, 5, 7, 9, 11):
        checks = rotated_checks(distance)
        all_generators = checks["X"] + checks["Z"]
        assert max(sum((generator >> i) & 1 for generator in all_generators) for i in range(distance**2)) <= 4
        for axis in ("Z", "X"):
            strip = orientation_strip(distance, axis)
            incidence = syndrome_incidence(checks, strip, distance, axis)
            for left, right in combinations(strip, 2):
                if sum(abs(x - y) for x, y in zip(left, right)) == 1:
                    assert set(incidence[left]).intersection(incidence[right])
                    neighbor_checks += 1

            for transverse in range(1, distance - 1):
                path = [site for site in strip if transverse_longitudinal(site, axis)[0] == transverse]
                for order in range(1, min(distance - 1, 3) + 1):
                    active = activated_generators(checks, path, distance, order)
                    selections = combinations(range(distance**2), order)
                    if distance > 5:
                        selections = (rng.sample(range(distance**2), order) for _ in range(180))
                    for selected in selections:
                        check_screening(path, axis, selected, active, distance)
                        straight_restriction_checks += 1

            for _ in range(80):
                open_sites = {site for site in strip if crossing_rng.random() < 0.75}
                if not has_site_crossing(open_sites, distance, axis):
                    continue
                path = syndrome_path(sorted(open_sites), incidence)
                assert path
                mask = bit_mask(path, distance)
                opposing = checks["Z" if axis == "X" else "X"]
                assert all((mask & check).bit_count() % 2 == 0 for check in opposing)
                assert sum(transverse_longitudinal(site, axis)[1] == 0 for site in path) == 1
                crossing_path_checks += 1
                for order in range(1, min(distance - 1, 3) + 1):
                    active = activated_generators(checks, path, distance, order)
                    for _ in range(24):
                        selected = crossing_rng.sample(range(distance**2), order)
                        check_screening(path, axis, selected, active, distance)
                        crossing_restriction_checks += 1

    print(f"Nearest-neighbor incidences checked: {neighbor_checks:,}")
    print(f"Screened restrictions of straight logical paths checked: {straight_restriction_checks:,}")
    print(f"Logical paths extracted from sampled site crossings: {crossing_path_checks:,}")
    print(f"Screened restrictions of those extracted paths checked: {crossing_restriction_checks:,}")


if __name__ == "__main__":
    main()
