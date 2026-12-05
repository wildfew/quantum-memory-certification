"""Exact small checks of syndrome randomization and Choi-channel compensation."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def parity(word):
    return word.bit_count() % 2


def xor_pauli(left, right):
    return left[0] ^ right[0], left[1] ^ right[1]


def sign(left, right):
    return (-1) ** parity((left[0] & right[1]) ^ (left[1] & right[0]))


def check_randomization():
    # The two independent generators ZII and IZI leave the third qubit logical.
    paulis = list(product(range(8), repeat=2))
    stabilizers = {(0, word) for word in range(4)}
    keys = range(4)
    correction = {syndrome: (syndrome | ((syndrome % 2) << 2), (syndrome // 2) << 2)
                  for syndrome in keys}
    successes = {syndrome: [error for error in paulis
                            if error[0] & 3 == syndrome and
                            xor_pauli(error, correction[syndrome]) in stabilizers]
                 for syndrome in keys}

    # The recovered trace can survive on both errors only within one success coset.
    for coset in successes.values():
        assert len(coset) == 4
        for left, right in product(coset, repeat=2):
            difference = xor_pauli(left, right)
            assert difference in stabilizers
            signed_sum = sum(sign((syndrome, 0), difference) for syndrome in keys)
            assert signed_sum == (4 if left == right else 0)

    # For each nonidentity G the instrument Pi_+, L Pi_- has Pauli success 1/2.
    # Its recovered success given a key equals the mass of its positive sector.
    denominator = 8
    for first, second, third in product(range(denominator + 1), repeat=3):
        fourth = denominator - first - second - third
        if fourth < 0:
            continue
        weights = (first, second, third, fourth)
        witness_passes = []
        for generator in stabilizers - {(0, 0)}:
            actual = sum(weight for syndrome, weight in zip(keys, weights)
                         if sign((syndrome, 0), generator) == 1)
            witness_passes.append(actual == denominator // 2)
        assert all(witness_passes) == (len(set(weights)) == 1)


def check_hash_and_compensation():
    # The columns of a three-bit simplex map are all the nonzero vectors.
    columns = tuple(range(1, 8))
    for row_combination in range(1, 8):
        assert sum(parity(row_combination & column) for column in columns) == 4

    observations = list(product((0, 1), repeat=len(columns)))
    images = {}
    for observed in observations:
        value = 0
        for bit, column in zip(observed, columns):
            if bit:
                value ^= column
        images[observed] = value

    typical_keys = {(1, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 1, 0)}
    trigger = {images[key] for key in typical_keys}
    assert trigger == {1, 6}
    gamma = Fraction(len(trigger), 8)
    assert all(images[key] in trigger for key in typical_keys)

    # Retaining any three active bits leaves the hash exactly uniform.
    for count in range(4):
        for touched in combinations(range(len(columns)), count):
            for fixed in product((0, 1), repeat=count):
                counts = Counter(images[observed] for observed in observations
                                 if tuple(observed[i] for i in touched) == fixed)
                assert len(counts) == 8 and len(set(counts.values())) == 1
                conditional_trigger = Fraction(sum(counts[value] for value in trigger), sum(counts.values()))
                assert conditional_trigger == gamma

    labels = list(product(range(2), range(4)))  # Syndrome and logical Pauli class.
    q = {label: Fraction(weight, 24) for label, weight in zip(labels, (5, 3, 2, 2, 4, 4, 3, 1))}
    shifted = {label: sum(q[label[0], logical] for logical in range(4)) / 4 for label in labels}
    compensate = {label: (q[label] - gamma * shifted[label]) / (1 - gamma) for label in labels}
    for law in (q, shifted, compensate):
        assert sum(law.values()) == 1 and all(probability >= 0 for probability in law.values())
        for syndrome in range(2):
            assert sum(law[syndrome, logical] for logical in range(4)) == Fraction(1, 2)
    for label in labels:
        assert gamma * shifted[label] + (1 - gamma) * compensate[label] == q[label]
        assert sum((shifted if value in trigger else compensate)[label]
                   for value in images.values()) / len(images) == q[label]


if __name__ == "__main__":
    check_randomization()
    check_hash_and_compensation()
    print("Syndrome characters, hash triggers and exact rational compensation passed.")
