"""Two-detector parity contrasts for the projected Willow graphs."""
import argparse
from pathlib import Path
import json
import math
import numpy as np
from willow_intervals import alpha_per_tail, kl_endpoint
from willow_paths import read_dem, projection, group_columns, DECODER, verify_inputs, BoundaryGraph

def interval(n, total, alpha, a):
    low = float(kl_endpoint(n, total, alpha, upper=False))
    high = float(kl_endpoint(n, total, alpha, upper=True))
    if low > a/(1+a):
        raise ValueError("branch excluded")
    l = -math.log1p(-(1+1/a)*low)
    u = -math.log1p(-(1+a)*high) if high < 1/(1+a) else math.inf
    return l, u

def experiment(inputs):
    files = verify_inputs(inputs)
    todo = []
    for name in files:
        path = inputs/name
        co, cols, ps = read_dem(path/'decoding_results'/DECODER/'error_model.dem')
        md = json.loads((path/'metadata.json').read_text())
        kept = projection(co,md['basis'],md['rounds'])
        signatures, groups, _ = group_columns(cols, kept)
        edges = [e for e,_ in signatures if len(e)==2]
        assert len(edges)==len(set(edges))
        todo.append((name,len(co),sorted(kept),edges,signatures))
    total = sum(len(kept)+len(edges) for _,_,kept,edges,_ in todo)
    alpha = alpha_per_tail(total)
    report = []
    for name, size, vertices, edges, signatures in todo:
        raw = np.fromfile(inputs/name/'detection_events.b8', dtype=np.uint8)
        data = np.unpackbits(raw.reshape(50000,-1)[25000:],axis=1,bitorder='little').T.copy()
        y = [(i,) for i in vertices]+edges
        counts = {s:int((data[s[0]] if len(s)==1 else data[s[0]]^data[s[1]]).sum()) for s in y}
        for J in (0.,.1):
            a=math.exp(2*J)
            limits = {s:interval(k,25000,alpha,a) for s,k in counts.items()}
            cap = lambda x: a/(1+a)*(-math.expm1(-max(x,0)))
            rows = []
            for i,j in edges:
                li,ui = limits[i,]
                lj,uj = limits[j,]
                lij,uij = limits[i,j]
                old = cap(min(ui,uj))
                U = min(ui,uj,(ui+uj-lij)/2)
                L = max(0,(li+lj-uij)/2)
                assert L<=U+1e-12
                bound = cap(U)
                rows.append([old, bound, old-bound, i,j, L])
            pair_caps = {(i,j):v for _,v,_,i,j,_ in rows}
            caps = np.array([min(.5,pair_caps[e] if len(e)==2 else cap(limits[e][1]))
                             for e,_ in signatures])
            graph = BoundaryGraph(signatures)
            shortest = graph.shortest_paths(2*np.sqrt(caps*(1-caps)))
            ar = np.array(rows)
            k = int(ar[:,2].argmax())
            _,_,_,i,j,_ = rows[k]
            report.append(dict(file=name,J=J,parities=total,interior=len(edges),
                shortest_sum=shortest["sum_lower"],
                improved=int((ar[:,2]>1e-10).sum()), positive_lower=int((ar[:,5]>1e-10).sum()),
                med_single=float(np.median(ar[:,0])),med_pair=float(np.median(ar[:,1])),
                best_pair=[i,j], best_counts=[counts[i,],counts[j,],counts[i,j]],
                best_caps=rows[k][:2]))
    return report

if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    results=experiment(args.inputs)
    args.out.write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')
    for r in results:
        print(r['file'],r['J'],r['improved'],r['interior'],r['positive_lower'],
              *[round(x,5) for x in (r['med_single'],r['med_pair'])],r['best_pair'],r['best_caps'])
