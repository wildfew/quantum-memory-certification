"""Lattice, alarm, and query tests for Appendix B.12."""
import unittest
from pathlib import Path
from itertools import product
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import local_patch as m
from pairs.pair_stabilizers import rotated_checks


class Fixed:
    def __init__(self, *positions):
        self.positions = iter(positions)

    def choice(self, values):
        return values[0]

    def randrange(self, *args):
        x = next(self.positions)
        assert x in range(*args)
        return x


class LocalTest(unittest.TestCase):
    def test_lattice(self):
        for d in (3, 5, 11, 17):
            expected = rotated_checks(d)
            for sector, axis in (("Z", "X"), ("X", "Z")):
                masks = set()
                for site in product(range(d), repeat=2):
                    ends = m._endpoints(d, sector, site)
                    self.assertEqual(len(ends), 2)
                    for v in ends:
                        if v is not None:
                            masks.add(sum(1 << (i*d+j) for i,j in m._support(d,v)))
                    if d == 11:
                        for r in (1, 3, 6):
                            self.assertLessEqual(len(m._ball(d, sector, [site], r)), (2*r+1)**2)
                self.assertEqual(masks, set(expected[axis]))

    def test_segments(self):
        self.assertFalse(m.segment_alarm(17, "X", set(), 3))
        self.assertTrue(m.segment_alarm(17, "X", {(4,5)}, 3))
        self.assertFalse(m.segment_alarm(131, "X", {(4,5)}, 129))
        self.assertTrue(m.segment_alarm(131, "X", {(4,5),(5,5)}, 128))
        # Check the long-segment search with all bulk edges marked.
        d = 131
        self.assertTrue(m.segment_alarm(d, "X", set(product(range(4,d-4),range(d))), 129))

    def test_probe_and_endpoint(self):
        d = m.L+1
        clean = {"X":set(), "Z":set()}
        seen = []
        def read(i,j):
            seen.append((i,j))
            return "Y"
        self.assertTrue(m.local_alarm(d,2,clean,read,Fixed(10,12,0,7)))
        self.assertEqual(seen, [(10,12),(10,19)])
        self.assertFalse(m.local_alarm(d,2,clean,read,Fixed(10,12,6,6)))
        self.assertTrue(m.local_alarm(d,1,clean,read,Fixed(10,12)))
        self.assertTrue(m.local_alarm(d,2,{"X":set(),"Z":{(10,11)}},read,Fixed()))
        self.assertEqual(len(seen), 3)
        self.assertLess(m.local_limit(d,2,10**22,0), .75)
        with self.assertRaises(ValueError):
            m.local_limit(17,2,1000,0)
        self.assertEqual(m.local_limit(17,1,1000,1000), .75)


if __name__ == "__main__":
    unittest.main()
