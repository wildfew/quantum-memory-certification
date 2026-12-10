from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, product


def tile_count_law(w):
    b = Fraction(2, w)
    return {1: Fraction(2, 3) * (1 - b), 2: b, 4: Fraction(1, 3) * (1 - b)}


def tile_pair_moments(w, rho):
    counts = tile_count_law(w)
    assert min(counts.values()) >= 0 and sum(counts.values()) == 1
    assert sum(k * prob for k, prob in counts.items()) == 2
    b = Fraction(2, w)
    distinct = sum(k * (k - 1) * prob for k, prob in counts.items()) / (w * (w - 1))
    assert distinct == b * b
    adjustment = (2 * w - 1) * rho / (1 - rho)
    assert 0 <= adjustment <= 1
    fixed_subset = Fraction(4 * 3, (2 * w) * (2 * w - 1))
    compensated = adjustment * fixed_subset + (1 - adjustment) * b * b
    assert rho * b + (1 - rho) * compensated == b * b
    return b, compensated


def tile_lanes(w, height):
    last_tile = max(0, (height - 1) // w - 1)
    vertical = [
        [
            [(row, column) for row in range(t * w, min((t + 2) * w, height))]
            for column in range(t % 2, 2 * w, 2)
        ]
        for t in range(last_tile + 1)
    ]
    horizontal = [
        [[(row, column) for column in range(2 * w)] for row in range(t * w, (t + 1) * w)]
        for t in range(1, last_tile + 1)
    ]
    return vertical, horizontal


def lane_memberships(w, height):
    memberships = defaultdict(dict)
    for orientation, tiles in enumerate(tile_lanes(w, height)):
        for tile, lanes in enumerate(tiles):
            for lane, sites in enumerate(lanes):
                for site in sites:
                    assert (orientation, tile) not in memberships[site]
                    assert all(key[0] != orientation for key in memberships[site])
                    memberships[site][orientation, tile] = lane
    return memberships


def check_pairs(a, w, height, slab_count):
    rho = min(Fraction(1, 2 * w), Fraction(1, slab_count))
    b, compensated = tile_pair_moments(w, rho)
    memberships = lane_memberships(w, height)
    pair_types = set()
    for site, other_site in combinations(product(range(height), range(2 * w)), 2):
        left, right = memberships[site], memberships[other_site]
        common_tiles = left.keys() & right.keys()
        shared_lanes = sum(left[tile] == right[tile] for tile in common_tiles)
        assert shared_lanes <= 1
        pair_types.add((len(left), len(right), shared_lanes))

    for left_flags, right_flags, shared_lanes in pair_types:
        left_coin_zero = (1 - a) / (1 - b) ** left_flags
        right_coin_zero = (1 - a) / (1 - b) ** right_flags
        assert 0 <= left_coin_zero <= 1 and 0 <= right_coin_zero <= 1
        independent_zero = (1 - b) ** (left_flags + right_flags - 2 * shared_lanes)
        if shared_lanes:
            active_zero = 1 - 2 * b + b
            inactive_zero = 1 - 2 * b + compensated
            shared_zero = rho * active_zero + (1 - rho) * inactive_zero
        else:
            shared_zero = 1
        joint_zero = left_coin_zero * right_coin_zero * independent_zero * shared_zero
        assert joint_zero == (1 - a) ** 2
    assert slab_count * rho == min(1, Fraction(slab_count, 2 * w))


def crosses(sites, height):
    reached = {site for site in sites if site[0] == 0}
    queue = deque(reached)
    while queue:
        row, column = queue.popleft()
        if row == height - 1:
            return True
        for neighbor in ((row - 1, column), (row + 1, column), (row, column - 1), (row, column + 1)):
            if neighbor in sites and neighbor not in reached:
                reached.add(neighbor)
                queue.append(neighbor)
    return False


def check_small_geometry():
    for w in (2, 3, 4):
        for height in range(1, 5 * w + 1):
            vertical, horizontal = tile_lanes(w, height)
            for lanes in product(*(vertical + horizontal)):
                sites = {site for lane in lanes for site in lane}
                assert crosses(sites, height), (w, height, lanes)


def check_narrow(a, w):
    b = Fraction(2, w)
    capacity = 4 * w
    rho = Fraction(1, capacity)
    fixed_subset = Fraction(8 * 7, capacity * (capacity - 1))
    assert Fraction(8, capacity) == b
    assert rho * b + (1 - rho) * fixed_subset == b * b
    coin_zero = (1 - a) / (1 - b)
    assert 0 <= coin_zero <= 1
    mixed_zero = 1 - 2 * b + rho * b + (1 - rho) * fixed_subset
    assert coin_zero**2 * mixed_zero == (1 - a) ** 2
    for width in range(1, 2 * w):
        prob = 1 - (1 - rho * b) ** width
        assert prob >= Fraction(width, 4 * w * w) >= width * a * a / 196


def main():
    check_small_geometry()
    for a in (Fraction(1, 2), Fraction(3, 8), Fraction(3, 10), Fraction(1, 20)):
        ratio = 6 / a
        w = -(-ratio.numerator // ratio.denominator)
        check_narrow(a, w)
        for slab_count in (1, 2 * w, 4 * w):
            tile_pair_moments(w, min(Fraction(1, 2 * w), Fraction(1, slab_count)))
    for height in (1, 12, 24, 25, 37):
        for slab_count in (1, 48):
            check_pairs(Fraction(1, 2), 12, height, slab_count)
    print("Exact moments, slab probability, and all small lane choices passed.")


if __name__ == "__main__":
    main()
