"""Audit the sign convention and the weight-ten example of Appendix B.10."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pairs.pair_stabilizers import bits, lattice_modes, rotated_checks, single_mode, syndromes


class SignedSupport(unittest.TestCase):
    def test_three_checks(self):
        d = 13
        checks = rotated_checks(d)["X"]
        def plaquette(k):
            return sum(1 << (r*d+c) for r in (k,k+1) for c in (k,k+1))
        c, a, tile, b = map(plaquette, (2,3,4,5))
        self.assertEqual((a ^ b ^ tile).bit_count(), 8)
        self.assertEqual((a ^ b ^ c).bit_count(), 10)
        modes = syndromes(checks, d*d)
        by_check = [set() for g in checks]
        for v in modes:
            for i in bits(v):
                by_check[i].add(v)
        u = (1 << checks.index(a)) | (1 << checks.index(b))
        self.assertIn(u, lattice_modes(d, checks, modes))
        # single_mode stores 8 times (-2 F_u), hence multiplication by -1
        # gives 16 times F_u, in the sign convention of the positivity proof.
        signed = {w:-v for w,v in single_mode(checks, u, modes, by_check).items()}
        self.assertEqual(signed[a ^ b ^ c], 1)
        self.assertLessEqual(max(w.bit_count() for w,v in signed.items() if v < 0), 8)
        self.assertEqual(max(w.bit_count() for w,v in signed.items() if v > 0), 10)
        self.assertEqual(sum(signed.values()), 0)


if __name__ == "__main__":
    unittest.main()
