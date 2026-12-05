#!/usr/bin/env python3
"""Verify the finite GF(2) identities used in Appendix C of the manuscript."""

import numpy as np


def identity(size):
    return np.eye(size, dtype=np.uint8)


def zeros(rows, columns):
    return np.zeros((rows, columns), dtype=np.uint8)


def multiply(left, right):
    return (left @ right) % 2


def block_diagonal(left, right):
    return np.block(
        [[left, zeros(left.shape[0], right.shape[1])],
         [zeros(right.shape[0], left.shape[1]), right]]
    )


def cyclic_matrix(size, offsets):
    matrix = zeros(size, size)
    for row in range(size):
        for offset in offsets:
            matrix[row, (row + offset) % size] = 1
    return matrix


def rank(matrix):
    work = matrix.copy()
    next_row = 0
    for column in range(work.shape[1]):
        candidates = np.flatnonzero(work[next_row:, column])
        if not len(candidates):
            continue
        pivot = next_row + candidates[0]
        work[[next_row, pivot]] = work[[pivot, next_row]]
        for row in np.flatnonzero(work[next_row + 1:, column]) + next_row + 1:
            work[row] ^= work[next_row]
        next_row += 1
    return next_row


def max_degrees(matrix):
    return int(matrix.sum(axis=1).max()), int(matrix.sum(axis=0).max())


def hgp_maps(first, second):
    m1, n1 = first.shape
    m2, n2 = second.shape
    syndrome = np.hstack((np.kron(first, identity(n2)),
                          np.kron(identity(m1), second.T)))
    boundary = np.vstack((np.kron(identity(n1), second.T),
                          np.kron(first, identity(m2))))
    return syndrome, boundary


def make_seed(size):
    # These small examples check the algebra and degree bookkeeping only.
    base = np.hstack((identity(size), cyclic_matrix(size, (0, 1))))
    expander_attachment = cyclic_matrix(size, (0, 1, 2))
    core = np.block([[base, expander_attachment],
                     [zeros(size, 2 * size), identity(size)]])
    repetition_length = 2 * size
    repetition = cyclic_matrix(repetition_length, (0, 1))
    old_seed = block_diagonal(core, repetition)
    row_map = np.block([[identity(repetition_length), identity(repetition_length)],
                        [zeros(repetition_length, repetition_length),
                         identity(repetition_length)]])
    new_seed = multiply(row_map, old_seed)
    assert np.array_equal(multiply(row_map, row_map), identity(4 * size))
    assert np.array_equal(new_seed, np.block([[core, repetition],
                                             [zeros(repetition_length, 3 * size),
                                              repetition]]))
    assert rank(core) == 2 * size
    assert rank(new_seed) == 4 * size - 1
    assert max_degrees(core) == (6, 4)
    assert max_degrees(new_seed) == (8, 4)
    return old_seed, row_map, new_seed


def verify_product(size_a, size_b):
    h1, t1, new_h1 = make_seed(size_a)
    h2, t2, new_h2 = make_seed(size_b)
    m1, n1 = h1.shape
    m2, n2 = h2.shape
    syndrome, boundary = hgp_maps(h1, h2)
    new_syndrome, new_boundary = hgp_maps(new_h1, new_h2)
    assert not multiply(syndrome, boundary).any()
    assert not multiply(new_syndrome, new_boundary).any()

    z_map = block_diagonal(identity(n1 * n2), np.kron(t1, t2.T))
    x_map = z_map.T  # z_map is involutory for the chosen row maps.
    syndrome_map = np.kron(t1, identity(n2))
    boundary_map = np.kron(identity(n1), t2.T)

    assert np.array_equal(multiply(x_map.T, z_map), identity(len(z_map)))
    assert np.array_equal(multiply(new_syndrome, z_map),
                          multiply(syndrome_map, syndrome))
    assert np.array_equal(multiply(z_map, boundary),
                          multiply(new_boundary, boundary_map))
    assert np.array_equal(new_syndrome.T,
                          multiply(multiply(x_map, syndrome.T), syndrome_map.T))
    assert max_degrees(x_map) == max_degrees(z_map) == (4, 4)

    qubits = n1 * n2 + m1 * m2
    logical_qubits = qubits - rank(syndrome) - rank(boundary)
    assert logical_qubits == qubits - rank(new_syndrome) - rank(new_boundary)
    assert logical_qubits == (size_a + 1) * (size_b + 1) + 1

    if size_a == size_b:
        diagonal_logical = np.concatenate((identity(n1).ravel(), identity(m1).ravel()))
        assert not multiply(new_syndrome, diagonal_logical).any()
        assert rank(np.column_stack((new_boundary, diagonal_logical))) == (
            rank(new_boundary) + 1
        )

    print(f"{size_a} x {size_b}: N={qubits}, logical qubits={logical_qubits}, "
          f"seed max (row, column) degrees={max_degrees(new_h1)}, "
          f"CSS conjugation max weights={max_degrees(z_map)}")


if __name__ == "__main__":
    for lengths in [(3, 3), (3, 4), (4, 5)]:
        verify_product(*lengths)
