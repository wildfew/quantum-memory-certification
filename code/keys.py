"""Construct minimal Pauli keys for a specified linear record/logical map.

Histories are binary integers in interleaved order X0, Z0, X1, Z1, ...
Rows are integer masks. A bit in a row denotes a history coordinate entering
that output parity, with no constant term. Use the *complete* record and a
linear reference frame for the logical coordinates. See the manuscript for
the visibility assumption on the last port. No circuit is inferred here.
"""
import argparse
import json
import secrets


def parity(x):
    return x.bit_count() & 1


def pair_swap(x, wires):
    even = ((1 << (2 * wires)) - 1) // 3
    return ((x & even) << 1) | ((x >> 1) & even)


def symplectic(x, y, wires):
    return parity(x & pair_swap(y, wires))


def signatures(x, rows):
    return sum(parity(x & row) << j for j, row in enumerate(rows))


def compile_keys(wires, rows):
    """Return a nullspace basis and dual physical frame basis over GF(2)."""
    if type(wires) is not int or wires < 1:
        raise ValueError("wires must be positive")
    rows = list(rows)
    dim = 2 * wires
    if any(type(r) is not int or not 0 <= r < (1 << dim) for r in rows):
        raise ValueError("row outside specified binary domain")
    pivots = []
    rank = 0
    for j in range(dim):
        idx = next((i for i in range(rank, len(rows)) if rows[i] >> j & 1), None)
        if idx is None:
            continue
        rows[rank], rows[idx] = rows[idx], rows[rank]
        for i in range(len(rows)):
            if i != rank and rows[i] >> j & 1:
                rows[i] ^= rows[rank]
        pivots.append(j)
        rank += 1
        if rank == len(rows):
            break
    free = sorted(set(range(dim)) - set(pivots))
    null = [(1 << j) | sum(((rows[i] >> j) & 1) << p for i, p in enumerate(pivots))
            for j in free]
    # Distinct target Paulis on the symplectic partners of free coordinates.
    return null, [1 << (j ^ 1) for j in free]


def draw(basis):
    """Use fresh private uniform bits. Do not reveal the realization to noise."""
    key = 0
    seed = secrets.randbits(len(basis))
    for i, x in enumerate(basis):
        if seed >> i & 1:
            key ^= x
    return key


def example(rounds):
    """Two data qubits stabilized by ZZ. Perfect syndrome after each interval."""
    if type(rounds) is not int or rounds < 1:
        raise ValueError("rounds must be positive")
    # H uses syndrome differences. In a frame with X0 as pure error, the
    # remaining two logical parities are X1 and Z0 xor Z1.
    return [5 << (4 * i) for i in range(rounds)] + [
        sum(a << (4 * i) for i in range(rounds)) for a in (4, 10)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    opt = parser.add_mutually_exclusive_group(required=True)
    opt.add_argument("--example", type=int, metavar="ROUNDS")
    opt.add_argument("--map", help='JSON with "wires" and "rows" (integer masks)')
    args = parser.parse_args()
    if args.example is not None:
        wires, rows = 2 * args.example, example(args.example)
    else:
        with open(args.map, encoding="utf8") as f:
            doc = json.load(f)
        wires, rows = doc["wires"], doc["rows"]
    kernel, basis = compile_keys(wires, rows)
    print(json.dumps(dict(wires=wires, rank=2*wires-len(kernel), key_bits=len(kernel),
                          kernel=kernel, physical_basis=basis), indent=2))
