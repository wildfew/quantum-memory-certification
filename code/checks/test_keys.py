"""Independent coherent two-round simulation, finite group checks and witnesses."""
from itertools import product
from math import sqrt, cos, sin
import random
import unittest
from keys import compile_keys, example, signatures, symplectic


def span(basis):
    vectors = [0]
    for x in basis:
        vectors += [v ^ x for v in vectors]
    return vectors


def act(word, x):
    """Pauli on two low data bits, using X^a Z^b with phase suppressed."""
    xx = (word & 1) + ((word >> 1) & 2)
    zz = ((word >> 1) & 1) + ((word >> 2) & 2)
    return x ^ xx, (-1)**((zz & x).bit_count())


def pauli(v, word):
    out = [0j]*len(v)
    for x, a in enumerate(v):
        y, phase = act(word, x)
        out[y] = phase*a
    return out


def random_unitary(seed):
    # Mix the four data states with a persistent environment qubit by
    # reproducible complex Givens rotations. The reference remains untouched.
    rng = random.Random(seed)
    out = [[float(i == j) for j in range(8)] for i in range(8)]
    for _ in range(80):
        i, j = rng.sample(range(8), 2)
        a, b = rng.random()*6, rng.random()*6
        c, z = cos(a), sin(a)*complex(cos(b), sin(b))
        out[i], out[j] = ([c*x + z*y for x, y in zip(out[i], out[j])],
                          [c*y - z.conjugate()*x for x, y in zip(out[i], out[j])])
    return out


def operation(v, u, key):
    v = pauli(v, key)
    out = [sum(u[i][j]*v[j+offset] for j in range(8))
           for offset in (0, 8) for i in range(8)]
    # Using equal Paulis instead of inverses only changes a global phase.
    return pauli(out, key)


def simulate(key, unitaries, table):
    # Index bits (data0, data1, environment, reference), input logical Bell.
    v = [0j]*16
    v[0] = v[11] = 1/sqrt(2)
    branches = {0: v}
    for t, u in enumerate(unitaries):
        nxt = {}
        for record, state in branches.items():
            new = operation(state, u, key >> (4*t) & 15)
            for s in (0, 1):
                nxt[record | (s << t)] = [
                    a if (i & 3).bit_count() % 2 == s else 0j for i, a in enumerate(new)]
        branches = nxt
    ans = 0.
    for r, v in branches.items():
        final = (r >> 1) & 1
        diffs = (r & 1) + 2*((r & 1) ^ final)
        corr = final ^ (5 if table[diffs] & 1 else 0) ^ (2 if table[diffs] & 2 else 0)
        f = pauli(v, corr)
        ans += sum(abs(f[e] + f[11+e])**2/2 for e in (0,4))
    return ans


def coefficients(u):
    # 2x2 environment matrices in a data Pauli expansion of U.
    return [[[sum(act(a, x)[1]*u[act(a,x)[0]+4*j][x+4*i] for x in range(4))/4
              for i in range(2)] for j in range(2)] for a in range(16)]


def diagonal(unitaries):
    first, second = map(coefficients, unitaries)
    out = []
    for hist in range(256):
        a, b = first[hist & 15], second[hist >> 4]
        out.append(sum(abs(sum(b[y][x]*a[x][0] for x in range(2)))**2 for y in range(2)))
    return out


class FrameTests(unittest.TestCase):
    def test_dimension(self):
        for t in range(1, 6):
            k, basis = compile_keys(2*t, example(t))
            self.assertEqual(len(k), 3*t-2)
            for i, v in enumerate(k):
                self.assertEqual(signatures(v, example(t)), 0)
                for j, r in enumerate(basis):
                    self.assertEqual(symplectic(v,r,2*t), int(i == j))
        self.assertEqual(compile_keys(1, [3,1,2]), ([], []))
        self.assertRaises(ValueError, compile_keys, 2, [16])

    def test_fidelity(self):
        for seed in (1, 29, 73):
            us = [random_unitary(seed), random_unitary(seed+1)]
            probabilities = diagonal(us)
            self.assertAlmostEqual(sum(probabilities), 1)
            rows = example(2)
            k, basis = compile_keys(4, rows)
            keys = span(basis)
            self.assertEqual(len(keys), 16)
            self.assertEqual(len(set(signatures(h,rows) for h in range(256))), 16)
            for table in ([0,0,0,0], [1,3,0,2], [3,1,2,3]):
                want = sum(p for h,p in enumerate(probabilities)
                           if (signatures(h,rows) >> 2) == table[signatures(h,rows) & 3])
                reduced = sum(simulate(r,us,table) for r in keys)/len(keys)
                full = sum(simulate(r,us,table) for r in range(256))/256
                self.assertAlmostEqual(want, reduced, places=12)
                self.assertAlmostEqual(want, full, places=12)
            # Every nonzero character is missed by uniform conditioning on
            # its kernel. A branch interferometer reads exactly that sign.
            for v in span(k)[1:]:
                plus = [r for r in keys if not symplectic(v,r,4)]
                self.assertEqual(len(plus), len(keys)//2)
                self.assertEqual(signatures(v, rows), 0)
                final_logical = 5 << 4
                self.assertEqual(signatures(final_logical, rows), 4)
                paths = {0, v, final_logical, v ^ final_logical}
                self.assertEqual(len(paths), 4)
                self.assertEqual(sum(signatures(h,rows) == 0 for h in paths), 2)


if __name__ == "__main__":
    unittest.main()
