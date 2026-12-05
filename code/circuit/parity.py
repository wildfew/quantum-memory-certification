"""Linear compression for the full record and data class in one CSS sector.

Output k of a measurement mask is the parity across all port-wire columns
whose encoded word has bit k set. The readout resource is a trusted parity
accumulator for each independent output; the slots are still probed in order.
"""
from pathlib import Path
import json
import argparse
import bb_pair_audit as bb


def compile_map(code, cycles, sector):
    n = 2*code.half
    checks = bb.gf2_basis(bb.check_rows(code,sector))
    columns = {}
    pivots = {}
    decode = []
    cost = 0
    for slot in bb.propagated_slots(code, cycles, sector):
        for index,(d,w) in enumerate(zip(slot.outcome_detectors[:2],slot.data[:2])):
            original = (d << n) | bb.gf2_reduce(w,checks)
            v, tag = original,0
            while v:
                lead = v.bit_length()-1
                if lead not in pivots:
                    pivots[lead] = (v,1 << len(decode))
                    decode.append(v)
                u,flag = pivots[lead]
                v ^= u
                tag ^= flag
            assert original == bb.xor_words(decode[j] for j in bb.support(tag))
            columns[slot.operation_index,index] = tag
            cost += tag.bit_count()
    assert len(decode) == (cycles+(2 if sector=="X" else 1))*code.half+6
    return columns,decode,cost


def generate():
    for code in (bb.GROSS,bb.TWO_GROSS):
        for t in (1,2,code.noisy_cycles):
            for sector in "XZ":
                cols,basis,cost = compile_map(code,t,sector)
                yield dict(n=2*code.half,T=t,sector=sector,rank=len(basis),
                           nonzero_columns=sum(map(bool,cols.values())),
                           accumulator_cnot_count=cost)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    rows=list(generate())
    if args.verify:
        assert rows==json.loads(Path(__file__).with_suffix(".json").read_text())
    print(json.dumps(rows,indent=2))
