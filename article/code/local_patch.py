"""Reference implementation of the local test in Appendix B.12.

The functions below illustrate the asymptotic argument, including its large
constants. For small patches use patch_audit.row_alarm and its own endpoint.
Supply the violated check anchors keyed by CHECK TYPE, not by error sector.
For each X or Z check its anchor is the top left corner of its 2 x 2 square,
including the virtual sites outside the patch for truncated boundary checks.
All coordinates start at zero as in pairs/pair_stabilizers.py.
"""
from math import ceil, log
from random import Random

L = 512 * 13**2


def _check(d, axis, a, b):
    if axis == "X":
        return -1 <= a < d and 0 <= b < d-1 and (a+b) % 2 == 0
    return 0 <= a < d-1 and -1 <= b < d and (a+b) % 2 == 1


def _support(d, anchor):
    i, j = anchor
    return {(a, b) for a in (i, i+1) for b in (j, j+1)
            if 0 <= a < d and 0 <= b < d}


def _endpoints(d, sector, site):
    """None means an open end. Terminals are never used for adjacency."""
    i, j = site
    axis = "Z" if sector == "X" else "X"
    ends = [(a, b) for a in (i-1, i) for b in (j-1, j) if _check(d, axis, a, b)]
    if len(ends) == 1:
        ends.append(None)
    return ends


def _ball(d, sector, sites, radius):
    reached = set(sites)
    layer = reached.copy()
    for _ in range(radius):
        if not layer:
            break
        near = {other for e in layer for v in _endpoints(d, sector, e)
                if v is not None for other in _support(d, v)}
        layer = near - reached
        reached.update(layer)
    return reached


def _bulk(d, sector, e):
    return 4 <= e[0 if sector == "X" else 1] < d-4


def dirty_sites(d, sector, violated):
    """Dirty bulk sites for the sector, using opposite-check syndromes."""
    axis = "Z" if sector == "X" else "X"
    checks = set(violated[axis])
    if not all(_check(d, axis, *v) for v in checks):
        raise ValueError("invalid violated check anchor")
    ends = {e for v in checks for e in _support(d, v)}
    return {e for e in _ball(d, sector, ends, 3) if _bulk(d, sector, e)}


def segment_alarm(d, sector, dirty, h):
    """Search simple h-edge segments with no internal terminal.

    It suffices to start in the (h-1)-neighborhood of a dirty site. At h<=128
    one dirty edge suffices since it lies on a straight logical of length d.
    """
    if not 1 <= h <= d:
        raise ValueError("invalid segment length")
    if not dirty or len(dirty)*128 < h:
        return False
    if h <= 128:
        return True
    for e in _ball(d, sector, dirty, h-1):
        a, b = _endpoints(d, sector, e)
        for start, end in ((a, b), (b, a)):
            # Terminals can only occur as endpoints. Distinguish the two
            # terminals by which side of the patch contains the boundary edge.
            side = 0 if sector == "X" else 1
            stack = [(end, frozenset((start, end)), 1, int(e in dirty), e)]
            while stack:
                v, visited, size, hits, last = stack.pop()
                if size == h:
                    if 128*hits >= h and not (
                        start is None and v is None and e[side] == last[side]
                    ):
                        return True
                    continue
                if v is None or 128*(hits+h-size) < h:
                    continue
                for f in _support(d, v):
                    if f == last:
                        continue
                    u, w = _endpoints(d, sector, f)
                    nxt = w if u == v else u
                    if nxt is not None and nxt in visited:
                        continue
                    stack.append((nxt, visited | {nxt}, size+1, hits+(f in dirty), f))
    return False


def local_alarm(d, order, violated, read_letter, rng: Random):
    """One independent run. Caller supplies fresh private coins and a callback.

    Only syndrome data and at most 'order' calls to read_letter(row, col) are
    used. An offset is sampled in a square as described in Appendix B.12.
    """
    if d < 17 or d % 2 == 0 or order not in (1, 2):
        raise ValueError("expected odd d>=17 and order 1 or 2")
    dirty = {}
    for axis in ("X", "Z"):
        dirty[axis] = dirty_sites(d, axis, violated)
        if segment_alarm(d, axis, dirty[axis], ceil(log(d))):
            return True
    sector = rng.choice(("X", "Z"))
    i, j = rng.randrange(d), rng.randrange(d)
    sites = [(i, j)]
    if order == 2:
        a, b = rng.randrange(-L, L+1), rng.randrange(-L, L+1)
        if max(abs(a), abs(b)) <= 6 or not (0 <= i+a < d and 0 <= j+b < d):
            return False
        sites.append((i+a, j+b))
    for site in sites:
        if not _bulk(d, sector, site) or site in dirty[sector]:
            return False
        letter = read_letter(*site)
        if letter not in ("I", "X", "Y", "Z"):
            raise ValueError("invalid Pauli letter")
        if letter not in (sector, "Y"):
            return False
    return True


def local_limit(d, order, runs, alarms, alpha=.05):
    """Large-patch upper limit, using only the proven detection range."""
    if type(d) is not int or d < 17 or d % 2 == 0 or order not in (1, 2):
        raise ValueError("expected odd d>=17 and order 1 or 2")
    if order == 2 and d < L:
        raise ValueError("pair detection proof requires d>=L; use the row test instead")
    if (type(runs) is not int or runs <= 0 or type(alarms) is not int
            or not 0 <= alarms <= runs or not 0 < alpha < 1):
        raise ValueError("invalid counts or noncoverage")
    factor = 256*d if order == 1 else 512*d*(2*L+1)**2
    return min(.75, 2*factor*(alarms*log(2)-log(alpha))/runs)
