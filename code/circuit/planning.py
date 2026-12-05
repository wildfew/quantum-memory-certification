"""Rebuild the pair columns of Table 4, including one noisy cycle."""
import bb_pair_audit as bb
import json


def rows():
    for code in (bb.GROSS,bb.TWO_GROSS):
        for t in (1,2):
            d={s:{"hook_pair_design": bb.hook_pair_design(
                code,bb.propagated_slots(code,t,s),s)} for s in "XZ"}
            assert d["X"]==d["Z"]
            yield dict(n=2*code.half,T=t,design=d["X"]["hook_pair_design"],
                       **bb.pooled_hook_numerical_row(d,code.data_distance,.001,2*10**9))


if __name__=="__main__":
    print(json.dumps(list(rows()),indent=2))
