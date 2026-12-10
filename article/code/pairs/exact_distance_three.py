"""Find and verify rational primal/dual certificates for the full d=3 pair LP.

Examples:
    python exact_distance_three.py --rate 3/7 --output distance_three.json
    python exact_distance_three.py --verify distance_three.json

Probabilities are represented as integer multiples of a common denominator.
HiGHS proposes certificates; the verifier uses only integer arithmetic to test them.
"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, lcm
from pathlib import Path
import json

import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack

from pair_stabilizers import rotated_checks, syndromes, xor_checks


N = 9
WORD_LIMIT = 1 << N
KERNEL_SIZE = 1024
PROBE_COUNT = 1 + N * 3 + N * (N - 1) // 2 * 9


def storage_model():
    checks = rotated_checks(3)
    x_logical = (1 << 0) | (1 << 3) | (1 << 6)
    z_logical = (1 << 0) | (1 << 1) | (1 << 2)
    assert all((g & z_logical).bit_count() % 2 == 0 for g in checks["X"])
    assert all((g & x_logical).bit_count() % 2 == 0 for g in checks["Z"])
    x_stabilizers = [xor_checks(checks["X"], mask) for mask in range(16)]
    z_stabilizers = [xor_checks(checks["Z"], mask) for mask in range(16)]
    kernel, logical = [], []
    for x_bit, z_bit in product(range(2), repeat=2):
        for x, z in product(x_stabilizers, z_stabilizers):
            x_word = x ^ (x_logical if x_bit else 0)
            z_word = z ^ (z_logical if z_bit else 0)
            kernel.append((x_word, z_word))
            logical.append(2 * x_bit + z_bit)
    assert len(set(kernel)) == KERNEL_SIZE

    x_syndrome = syndromes(checks["Z"], N)
    z_syndrome = syndromes(checks["X"], N)
    x_values = [xor_checks(x_syndrome, word) for word in range(WORD_LIMIT)]
    z_values = [xor_checks(z_syndrome, word) for word in range(WORD_LIMIT)]
    assert all(x_values[x] == z_values[z] == 0 for x, z in kernel)
    representatives = {}
    for x, z in product(range(WORD_LIMIT), repeat=2):
        key = 16 * x_values[x] + z_values[z]
        if key not in representatives or (x | z).bit_count() < representatives[key][0]:
            representatives[key] = ((x | z).bit_count(), x, z)
    assert len(representatives) == 256

    # The LP lives in syndrome-zero coordinates after translating each coset by
    # its representative. All translated letter probes remain available.
    rows, columns = [], []
    pairs = tuple(combinations(range(N), 2))
    for column, (x, z) in enumerate(kernel):
        letters = [((x >> i) & 1) | (((z >> i) & 1) << 1) for i in range(N)]
        active = [0]
        active.extend(1 + 3 * i + letter - 1 for i, letter in enumerate(letters) if letter)
        for j, (i, k) in enumerate(pairs):
            if letters[i] and letters[k]:
                active.append(1 + 3 * N + 9 * j + 3 * (letters[i] - 1) + letters[k] - 1)
        rows.extend(active)
        columns.extend([column] * len(active))
    probes = csr_matrix((np.ones(len(rows), dtype=np.int64), (rows, columns)),
                        shape=(PROBE_COUNT, KERNEL_SIZE))
    classes = np.equal(np.arange(4)[:, None], logical).astype(np.int64)
    return np.array(kernel), representatives, probes, classes


def noise_integers(rate):
    zero = 3 * (rate.denominator - rate.numerator)
    nonzero = rate.numerator
    divisor = gcd(zero, nonzero)
    return zero // divisor, nonzero // divisor


def reference_integer_mass(kernel, rep, rate):
    zero, nonzero = noise_integers(rate)
    weights = [int(x | z).bit_count() for x, z in kernel ^ np.asarray(rep)]
    masses = [zero ** (N - w) * nonzero ** w for w in range(N + 1)]
    common = (zero + 3 * nonzero) ** N
    return np.array([masses[w] for w in weights], dtype=np.int64), common


def rational_vector(vector, bound):
    values = [Fraction(float(x)).limit_denominator(bound) for x in vector]
    denominator = lcm(*(x.denominator for x in values))
    return denominator, {i: x.numerator * (denominator // x.denominator)
                         for i, x in enumerate(values) if x}


def exact_product(matrix, vector):
    """Multiply a sparse integer matrix by a sparse integer map."""
    matrix = matrix.tocsc()
    totals = [0] * matrix.shape[0]
    for j, value in vector.items():
        for i in range(matrix.indptr[j], matrix.indptr[j + 1]):
            totals[matrix.indices[i]] += int(matrix.data[i]) * value
    return totals


def check_primal(probes, classes, rhs, certificate):
    denominator, raw = certificate
    raw = dict(raw)
    objective = raw.pop(KERNEL_SIZE, 0)
    if denominator <= 0 or objective < 0 or any(
            j < 0 or j >= KERNEL_SIZE or x < 0 for j, x in raw.items()):
        raise ValueError("Invalid primal signs or index")
    if exact_product(probes, raw) != [int(v) * denominator for v in rhs]:
        raise ValueError("Primal marginals differ from the reference")
    if any(value > objective for value in exact_product(csr_matrix(classes), raw)):
        raise ValueError("Primal class mass exceeds the epigraph variable")
    return Fraction(objective, denominator)


def check_dual(probes, classes, rhs, certificate):
    denominator, raw = certificate
    raw = dict(raw)
    if denominator <= 0 or any(j < 0 or j >= PROBE_COUNT + 4 for j in raw):
        raise ValueError("Invalid dual denominator or index")
    class_coefficients = [raw.get(PROBE_COUNT + j, 0) for j in range(4)]
    if any(value > 0 for value in class_coefficients) or sum(class_coefficients) < -denominator:
        raise ValueError("Invalid dual inequality multipliers")
    dual_matrix = csr_matrix(np.vstack((probes.toarray(), classes)))
    if any(value > 0 for value in exact_product(dual_matrix.T, raw)):
        raise ValueError("Dual coefficient on a Pauli word is positive")
    value = sum(int(rhs[j]) * x for j, x in raw.items() if j < PROBE_COUNT)
    return Fraction(value, denominator)


def exactify(candidate, checker):
    failure = None
    for bound in (1, 4, 10, 40, 100, 400, 1000, 4000, 10000, 40000):
        certificate = rational_vector(candidate, bound)
        try:
            value = checker(certificate)
        except ValueError as error:
            failure = error
        else:
            denominator, raw = certificate
            return value, (denominator, list(raw.items()))
    raise ValueError(f"Could not reconstruct a rational point: {failure}")


def prime_candidates():
    for candidate in range(1_000_000_007, 999_998_000, -2):
        if all(candidate % k for k in range(3, isqrt(candidate) + 1, 2)):
            yield candidate


def solve_mod_prime(matrix, rhs, prime):
    """Solve an integer linear system over a prime field."""
    augmented = np.column_stack((matrix, rhs)) % prime
    for col in range(len(rhs)):
        pivot = np.flatnonzero(augmented[col:, col])
        if not pivot.size:
            return None
        row = col + pivot[0]
        augmented[[col, row]] = augmented[[row, col]]
        leading = augmented[col, col:]
        leading[:] = (leading * pow(int(leading[0]), -1, prime)) % prime
        pending = augmented[col + 1:, col:]
        pending[:] = (pending - pending[:, :1] * leading) % prime
    solution = augmented[:, -1].copy()
    for col in reversed(range(len(rhs))):
        # Reduce each product before the sum to keep signed 64-bit arithmetic exact.
        contribution = np.sum(augmented[col, col + 1:-1] * solution[col + 1:] % prime)
        solution[col] = (solution[col] - contribution) % prime
    return solution


def rational_residue(residue, modulus):
    """Recover a rational with moderately sized numerator and denominator."""
    bound = isqrt(modulus // 2)
    a, b = modulus, residue
    c, d = 0, 1
    while abs(b) > bound:
        quotient = a // b
        a, b = b, a - quotient * b
        c, d = d, c - quotient * d
    if not d or abs(d) > bound:
        return None
    return Fraction(b, d)


def reconstruct(matrix, rhs, candidate, checker):
    """Recover a rational vertex from the active constraints at a floating point."""
    support = np.flatnonzero(np.abs(candidate) > 1e-7)
    active = matrix[:, support]
    _, triangular, pivots = qr(active.T, pivoting=True, mode="economic")
    if np.count_nonzero(np.abs(np.diag(triangular)) > 1e-7) != len(support):
        raise ValueError("Active constraints did not specify a vertex")
    selected = pivots[:len(support)]
    square = active[selected]
    target = rhs[selected]

    residues = [0] * len(support)
    modulus = 1
    for prime in prime_candidates():
        result = solve_mod_prime(square, target, prime)
        if result is None:
            continue
        recip = pow(modulus, -1, prime)
        residues = [old + modulus * ((int(new) - old) * recip % prime)
                    for new, old in zip(result, residues)]
        modulus *= prime
        values = [rational_residue(r, modulus) for r in residues]
        if any(value is None for value in values):
            continue
        denominator = lcm(*(value.denominator for value in values))
        raw = [(int(j), value.numerator * (denominator // value.denominator))
               for j, value in zip(support, values) if value]
        certificate = denominator, raw
        try:
            return checker(certificate), certificate
        except ValueError:
            if modulus.bit_length() > 300:
                raise
    raise ValueError("Failed rational reconstruction from modular systems")


def solve(rate, path, limit):
    kernel, representatives, probes, classes = storage_model()
    _, r, pivots = qr(probes.toarray().T, pivoting=True, mode="economic")
    rank = np.count_nonzero(np.abs(np.diag(r)) > 1e-7)
    selected = np.sort(pivots[:rank])
    eq = hstack((probes[selected], np.zeros((rank, 1)))).tocsr()
    ub = csr_matrix(np.column_stack((classes, -np.ones(4))))
    objective = np.zeros(KERNEL_SIZE + 1)
    objective[-1] = 1
    primal_equalities = eq.toarray().astype(np.int64)
    primal_inequalities = ub.toarray().astype(np.int64)
    dual_matrix = np.row_stack((probes.toarray(), classes)).T
    dual_epigraph = np.concatenate((np.zeros(PROBE_COUNT, dtype=np.int64), -np.ones(4, dtype=np.int64)))

    certificates = {}
    if path.exists():
        previous = json.loads(path.read_text(encoding="utf-8"))
        if Fraction(previous["p"]) != rate:
            raise ValueError("The existing output contains a different noise rate")
        certificates = previous["syndromes"]

    for syndrome, (_, x, z) in sorted(representatives.items()):
        if str(syndrome) in certificates:
            continue
        mass, common = reference_integer_mass(kernel, (x, z), rate)
        rhs = probes @ mass
        floating = linprog(objective, A_eq=eq, b_eq=rhs[selected], A_ub=ub,
                           b_ub=np.zeros(4), method="highs-ds",
                           options={"primal_feasibility_tolerance": 1e-8,
                                    "dual_feasibility_tolerance": 1e-8})
        if not floating.success:
            raise ValueError(f"Syndrome {syndrome}, optimizer status: {floating.message}")
        dual = np.zeros(PROBE_COUNT + 4)
        dual[selected] = floating.eqlin.marginals
        dual[-4:] = floating.ineqlin.marginals
        check_p = lambda cert: check_primal(probes, classes, rhs, cert)
        check_d = lambda cert: check_dual(probes, classes, rhs, cert)
        tight_classes = np.flatnonzero(np.abs(floating.ineqlin.residual) < 1e-6)
        primal_active = np.row_stack((primal_equalities, primal_inequalities[tight_classes]))
        primal_rhs = np.concatenate((rhs[selected], np.zeros(len(tight_classes), dtype=np.int64)))
        tight_words = np.flatnonzero(np.abs(floating.lower.marginals[:-1]) < 1e-7)
        dual_active = np.row_stack((dual_matrix[tight_words], dual_epigraph))
        dual_rhs = np.concatenate((np.zeros(len(tight_words), dtype=np.int64), np.ones(1, dtype=np.int64)))
        try:
            primal_value, primal_cert = exactify(floating.x, check_p)
        except ValueError:
            try:
                primal_value, primal_cert = reconstruct(primal_active, primal_rhs, floating.x, check_p)
            except ValueError as error:
                raise ValueError(f"Syndrome {syndrome}: primal reconstruction: {error}") from error
        try:
            dual_value, dual_cert = exactify(dual, check_d)
        except ValueError:
            try:
                dual_value, dual_cert = reconstruct(dual_active, dual_rhs, dual, check_d)
            except ValueError as error:
                raise ValueError(f"Syndrome {syndrome}: dual reconstruction: {error}") from error
        if primal_value != dual_value:
            primal_value, primal_cert = reconstruct(primal_active, primal_rhs, floating.x, check_p)
            dual_value, dual_cert = reconstruct(dual_active, dual_rhs, dual, check_d)
            if primal_value != dual_value:
                raise ValueError(f"Syndrome {syndrome}: exact duality gap {primal_value - dual_value}")
        certificates[str(syndrome)] = {"primal": primal_cert, "dual": dual_cert}
        print(f"Syndrome {syndrome:3}: maximum class mass {primal_value / common}", flush=True)
        path.write_text(json.dumps({"p": str(rate), "syndromes": certificates}) + "\n",
                        encoding="utf-8")
        if limit and len(certificates) >= limit:
            return
    verify(path)


def verify(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    rate = Fraction(data["p"])
    kernel, representatives, probes, classes = storage_model()
    solved = data["syndromes"]
    if {int(s) for s in solved} != set(representatives):
        raise ValueError("Certificates must cover all 256 syndromes")
    success = Fraction()
    for syndrome, (_, x, z) in representatives.items():
        mass, common = reference_integer_mass(kernel, (x, z), rate)
        rhs = probes @ mass
        cert = solved[str(syndrome)]
        primal = check_primal(probes, classes, rhs, cert["primal"])
        dual = check_dual(probes, classes, rhs, cert["dual"])
        if primal != dual:
            raise ValueError(f"Syndrome {syndrome}: nonzero rational duality gap")
        success += primal / common
    risk = 1 - success
    print(f"Verified d=3 p={rate}: J_2={risk} ({float(risk):.12g})")
    return risk


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rate", type=Fraction, default=Fraction(3, 7))
    parser.add_argument("--output", type=Path, default=Path("distance_three.json"))
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    else:
        solve(args.rate, args.output, args.limit)
