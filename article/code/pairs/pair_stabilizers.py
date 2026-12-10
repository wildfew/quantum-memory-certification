"""Exact signed pair corrections for fair stabilizer tiles on a rotated patch.

Run `python pair_stabilizers.py` to check the straight interior constructions.
Coefficients are integers in units of 1/8. The single-mode discrepancy
is -2 F_u in the notation of Appendix B.10. Positive entries here are the
negative atoms of F_u used in the probability lower bound.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def rotated_checks(distance):
    if distance < 3 or distance % 2 == 0:
        raise ValueError("Expected an odd distance of at least three")

    def mask(sites):
        return sum(1 << (distance * row + col) for row, col in sites)

    checks = {"X": [], "Z": []}
    for row in range(distance - 1):
        for col in range(distance - 1):
            axis = "X" if (row + col) % 2 == 0 else "Z"
            checks[axis].append(mask(((row, col), (row + 1, col),
                                      (row, col + 1), (row + 1, col + 1))))
    for index in range(distance - 1):
        row = 0 if index % 2 else distance - 1
        col = distance - 1 if index % 2 else 0
        checks["X"].append(mask(((row, index), (row, index + 1))))
        checks["Z"].append(mask(((index, col), (index + 1, col))))
    return checks


def syndromes(checks, n):
    return tuple(sum(1 << j for j, word in enumerate(checks) if word >> i & 1)
                 for i in range(n))


def xor_checks(generators, selection):
    value = 0
    for j in bits(selection):
        value ^= generators[j]
    return value


def straight_tiles(distance, generators, column):
    """Disjoint X checks that tile two adjacent columns, including one half-check."""
    logical = sum(1 << (distance * r + column) for r in range(distance))
    neighboring_column = logical << 1
    band = logical | neighboring_column
    tiles = tuple(word for word in generators if word & band == word)
    if sum(tiles) != band or any(a & b for a, b in combinations(tiles, 2)):
        raise ValueError("The selected X checks do not partition the band")
    return tiles, logical


def observed_discrepancy(n, generators, tiles, logical):
    """Character values of a logical shift of fair tiles minus the fair tiles."""
    tiles_by_site = [0] * n
    for j, tile in enumerate(tiles):
        if tile not in generators:
            raise ValueError("A tile is not an X-check generator")
        for i in bits(tile):
            if tiles_by_site[i]:
                raise ValueError("The tiles overlap")
            tiles_by_site[i] = 1 << j
    if any(tiles_by_site[i] == 0 for i in bits(logical)):
        raise ValueError("The logical support is not covered by the tiles")

    t = syndromes(generators, n)
    observed = {0: 0}
    observed.update(dict.fromkeys(t, 0))
    for i, j in combinations(range(n), 2):
        same_tile = tiles_by_site[i] == tiles_by_site[j] != 0
        odd_logical = (logical >> i ^ logical >> j) & 1
        discrepancy = -2 if same_tile and odd_logical else 0
        character = t[i] ^ t[j]
        if observed.setdefault(character, discrepancy) != discrepancy:
            raise ValueError("The character discrepancy has inconsistent aliases")
    return observed


def signed_correction(generators, observed):
    """Realize the observed character values with positive words of weight at most eight."""
    affected = {mode: value for mode, value in observed.items() if value}
    if any(mode.bit_count() != 2 or value != -2 for mode, value in affected.items()):
        raise ValueError("Each affected character must be a two-check mode of value -2")

    triples = set()
    for mode, value in observed.items():
        if value == 0 and mode.bit_count() == 3:
            if any(mode & pair == pair for pair in affected):
                raise ValueError("An observed three-check mode contains an affected pair")
        if mode.bit_count() != 4:
            continue
        indices = tuple(bits(mode))
        for a, b in combinations(indices, 2):
            pair = (1 << a) | (1 << b)
            if pair in affected:
                triples.update(pair | (1 << j) for j in indices if j not in (a, b))

    return expand_coefficients(generators, affected, triples)


def expand_coefficients(generators, affected, triples):
    """Expand the inclusion/exclusion characters and collect physical words."""

    coefficients = affected.copy()
    for triple in triples:
        coefficients[triple] = -sum(
            affected.get((1 << a) | (1 << b), 0)
            for a, b in combinations(bits(triple), 2)
        ) // 2

    by_checks = Counter()
    for selection, coefficient in coefficients.items():
        coefficient *= 8 >> selection.bit_count()
        subset = selection
        while True:
            by_checks[subset] += coefficient * (-1) ** subset.bit_count()
            if not subset:
                break
            subset = (subset - 1) & selection

    physical = Counter()
    for selection, coefficient in by_checks.items():
        if coefficient > 0 and selection.bit_count() > 2:
            raise ValueError("A positive term uses more than two generators")
        if coefficient:
            physical[xor_checks(generators, selection)] += coefficient
    return {word: coeff for word, coeff in physical.items() if coeff}


def verify(n, generators, tiles, logical, signed):
    """Check all probe characters directly, independent of the coefficient construction."""
    from itertools import chain

    queries = chain((0,), (1 << i for i in range(n)),
                    ((1 << i) | (1 << j) for i, j in combinations(range(n), 2)))
    support = [(word, coeff) for word, coeff in signed.items() if coeff]
    for query in queries:
        expected = 0
        if (query & logical).bit_count() % 2 and all(
                (query & tile).bit_count() % 2 == 0 for tile in tiles):
            expected = -16
        actual = sum(coeff * (-1) ** ((word & query).bit_count() % 2)
                     for word, coeff in support)
        if actual != expected:
            raise ValueError(f"Discrepancy on query mask {query:#x}")
    if max((word.bit_count() for word, coeff in support if coeff > 0), default=0) > 8:
        raise ValueError("A positive word has weight greater than eight")
    assert sum(signed.values()) == 0


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("distances", type=int, nargs="*", default=(7, 9, 11, 13, 17))
    parser.add_argument("--lattice", action="store_true", help="Verify single modes on the tile lattice")
    args = parser.parse_args()
    for distance in args.distances:
        if args.lattice:
            print_lattice_certificate(distance)
            continue
        checks = rotated_checks(distance)
        for column in range(2, distance - 3):
            tiles, logical = straight_tiles(distance, checks["X"], column)
            assert all((logical & word).bit_count() % 2 == 0 for word in checks["Z"])
            observed = observed_discrepancy(distance**2, checks["X"], tiles, logical)
            signed = signed_correction(checks["X"], observed)
            verify(distance**2, checks["X"], tiles, logical, signed)
            positive_weight = max(word.bit_count() for word, c in signed.items() if c > 0)
            positive_mass = sum(c for c in signed.values() if c > 0)
            print(f"d={distance}, columns={column}/{column+1}, {len(signed)} terms, "
                  f"positive weight {positive_weight}, positive mass {positive_mass}/8")


def lattice_modes(distance, generators, site_modes):
    """Two outside checks of pairs inside the even-anchor tiles in the interior band."""
    tile_modes = set()
    for row in range(0, distance, 2):
        for col in range(4, distance - 5, 2):
            sites = [r * distance + c for r in (row, row + 1) if r < distance
                     for c in (col, col + 1)]
            tile = sum(1 << i for i in sites)
            assert tile in generators
            for i, j in combinations(sites, 2):
                mode = site_modes[i] ^ site_modes[j]
                assert mode.bit_count() == 2
                tile_modes.add(mode)
    return tile_modes


def single_mode(generators, active, site_modes, checks_to_site_modes):
    """Construct the localized negative character for one affected two-check mode."""
    a, b = tuple(bits(active))
    singletons = {mode for mode in site_modes if mode.bit_count() == 1}
    assert all(1 << check not in singletons for check in (a, b))
    assert active not in site_modes
    triples = set()
    for left in checks_to_site_modes[a]:
        for right in checks_to_site_modes[b]:
            if left & right or left.bit_count() != 2 or right.bit_count() != 2:
                continue
            union = left | right
            triples.update(active | (1 << j) for j in bits(union ^ active))
    return expand_coefficients(generators, {active: -2}, triples)


def print_lattice_certificate(distance):
    n = distance**2
    generators = rotated_checks(distance)["X"]
    site_modes = syndromes(generators, n)
    indexed_site_modes = [set() for _ in generators]
    for mode in site_modes:
        for j in bits(mode):
            indexed_site_modes[j].add(mode)
    queries_by_mode = {}
    for i, j in combinations(range(n), 2):
        queries_by_mode.setdefault(site_modes[i] ^ site_modes[j], set()).add((i, j))

    candidates = lattice_modes(distance, generators, site_modes)
    maximum_mass, maximum_weight, maximum_area = 0, 0, 0
    for mode in sorted(candidates):
        signed = single_mode(generators, mode, site_modes, indexed_site_modes)
        single_moments, pair_moments = Counter(), Counter()
        area = 0
        for word, coefficient in signed.items():
            local_sites = tuple(bits(word))
            for i in local_sites:
                single_moments[i] += coefficient
            for pair in combinations(local_sites, 2):
                pair_moments[pair] += coefficient
            area |= word
        assert not any(single_moments.values()) and sum(signed.values()) == 0
        observed = {pair: value for pair, value in pair_moments.items() if value}
        assert observed == dict.fromkeys(queries_by_mode[mode], -4)
        maximum_mass = max(maximum_mass, sum(c for c in signed.values() if c > 0))
        maximum_weight = max(maximum_weight, max(w.bit_count() for w, c in signed.items() if c > 0))
        maximum_area = max(maximum_area, area.bit_count())
    assert maximum_weight <= 8
    print(f"d={distance}, {len(candidates)} isolated two-check modes, "
          f"positive weight <= {maximum_weight}, positive mass <= {maximum_mass}/8, "
          f"at most {maximum_area} sites per correction")


if __name__ == "__main__":
    main()
