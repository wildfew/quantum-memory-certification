"""Record-only CSS decoder and independent-sector Monte Carlo benchmark."""
from collections import defaultdict
from functools import lru_cache
from random import Random
from math import log1p
import bb_pair_audit as bb


class Decoder:
    def __init__(self, code, cycles, sector, terminal=False):
        self.code = code
        self.slots = bb.propagated_slots(code, cycles, sector)
        self.basis = bb.gf2_basis(bb.check_rows(code, sector))
        opposite = bb.check_rows(code, "Z" if sector == "X" else "X")
        self.pure = {}
        for j in range(2 * code.half):
            s = sum(1 << i for i, row in enumerate(opposite) if row >> j & 1)
            w = 1 << j
            while s:
                i = s.bit_length()-1
                if i not in self.pure:
                    self.pure[i] = s,w
                    break
                d, v = self.pure[i]
                s ^= d
                w ^= v
        self.lookup = {slot.operation_index:slot for slot in self.slots}
        self.terminal = terminal
        self.words = {}
        self.cover = defaultdict(list)
        self.groups = defaultdict(list)
        for slot in self.slots:
            self.groups[slot.kind].append(tuple(zip(slot.outcome_detectors, slot.data)))
            for d,w in zip(slot.outcome_detectors,slot.data):
                if terminal:
                    d = self.close(d)
                if d and d not in self.words:
                    self.words[d] = w
                    for i in bb.support(d):
                        self.cover[i].append(d)
        self.conflict = {i:0 for i in self.cover}
        for i, cols in self.cover.items():
            for col in cols:
                self.conflict[i] |= col
        self.decode = lru_cache(maxsize=20000)(self._decode)

    def close(self, d):
        h = self.code.half
        s = 0
        while d:
            s ^= d & ((1 << h)-1)
            d >>= h
        return s

    def _decode(self, d):
        # Correct using only observed detector offsets.
        from heapq import heappush, heappop

        def priority(x,g):
            # Greedy packing of defects which no single column can cover in pairs.
            r = 0
            wt = x.bit_count()
            while x:
                x &= ~self.conflict[(x & -x).bit_length()-1]
                r += 1
            return (5*g+5*r+wt, wt, g)

        queue = [(priority(d,0),0,d,0)]
        seen = {d:0}
        serial = 0
        for _ in range(96):
            if not queue:
                break
            (_, wt, g), _, x, partial = heappop(queue)
            if not x:
                return partial
            if g > seen[x]:
                continue
            if x in self.words:
                return partial ^ self.words[x]
            i = (x & -x).bit_length()-1
            for col in self.cover[i]:
                y = x ^ col
                if seen.get(y,100000) <= g+1:
                    continue
                seen[y] = g+1
                serial += 1
                heappush(queue,(priority(y,g+1),serial,y,partial^self.words[col]))
        w = 0
        s = self.close(d)
        while s:
            a,v = self.pure[s.bit_length()-1]
            w ^= v
            s ^= a
        return w

    def draw(self, p, rng):
        if not 0 <= p <= 1:
            raise ValueError("Invalid error probability")
        if p == 0:
            return 0,0
        d = w = 0
        for kind, group in self.groups.items():
            rate = p*bb.RATE_NUMERATOR[kind]/15
            if not rate:
                continue
            hazard = float("inf") if rate == 1 else -log1p(-rate)
            j = -1
            while True:
                draw = -log1p(-rng.random())
                if draw >= hazard*(len(group)-j):
                    break
                j += 1 + int(draw/hazard)
                if j >= len(group):
                    break
                a,v = rng.choice(group[j])
                d ^= a
                w ^= v
        return d,w

    def failed(self,d,w):
        correction = self.decode(self.close(d) if self.terminal else d)
        residual = w ^ correction
        return bool(residual and bb.gf2_reduce(residual, self.basis))


    def observe(self, projections):
        """Input is a sparse dict, operation index -> nonzero sector mask."""
        d = w = 0
        for j, mask in projections.items():
            slot = self.lookup[j]
            if not 1 <= mask <= len(slot.data):
                raise ValueError("Invalid wire mask")
            d ^= slot.outcome_detectors[mask-1]
            w ^= slot.data[mask-1]
        return self.failed(d,w)


def benchmark(code, cycles, shots, seed, p=0.001):
    rng = Random(seed)
    full = [Decoder(code, cycles, sector) for sector in "XZ"]
    last = [Decoder(code, cycles, sector, True) for sector in "XZ"]
    counts = [0]*4
    n_x = 0
    for _ in range(shots):
        j = rng.randrange(2)
        n_x += j == 0
        d,w = full[j].draw(p,rng)
        f = full[j].failed(d,w)
        l = last[j].failed(d,w)
        counts[2*int(l)+int(f)] += 1
    def report(x):
        return dict(misses=x, upper95=min(1.,2*bb.cp_upper(x, shots, 0.05)),
                    upper_joint=min(1.,2*bb.cp_upper(x,shots,0.05/12)))
    return dict(n=code.half*2, cycles=cycles, p=p, shots=shots, seed=seed,
                X_shots=n_x, neither_fullOnly_terminalOnly_both=counts,
                full=report(counts[1]+counts[3]), terminal=report(counts[2]+counts[3]))


def run():
    for code in (bb.GROSS, bb.TWO_GROSS):
        for t in (1,2,code.noisy_cycles):
            yield benchmark(code,t,100000 if t<=2 else 2000,812031+code.half*100+t)


if __name__=="__main__":
    import argparse, json
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Rebuild all six simulated experiments")
    parser.add_argument("--score",type=Path,help="Score complete independent shots with iid fair sector choices as sparse JSON lines")
    parser.add_argument("--qubits",type=int,choices=[144,288])
    parser.add_argument("--cycles",type=int)
    parser.add_argument("--terminal",action="store_true")
    args=parser.parse_args()
    if args.out and not args.score:
        results=[]
        for row in run():
            print(row,flush=True)
            results.append(row)
        args.out.write_text(json.dumps(results,indent=2)+"\n",encoding="utf8")
    elif args.score and args.qubits and args.cycles and args.cycles>0 and not args.out:
        code = bb.GROSS if args.qubits==144 else bb.TWO_GROSS
        dec = {s:Decoder(code,args.cycles,s,args.terminal) for s in "XZ"}
        n=x=0
        with args.score.open(encoding="utf8") as stream:
            for line in stream:
                obj=json.loads(line)
                pairs=obj["masks"]
                if not all(type(j) is int and type(m) is int for j,m in pairs) or len(dict(pairs))!=len(pairs):
                    raise ValueError("Expected unique integer operation indices and integer masks")
                x+=dec[obj["sector"]].observe(dict(pairs))
                n+=1
        print(json.dumps(dict(shots=n,misses=x,upper95=min(1.,2*bb.cp_upper(x,n,0.05)))))
    else:
        parser.error("Use --out FILE or --score FILE --qubits N --cycles T")
