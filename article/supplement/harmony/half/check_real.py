"""Independent Python reconstruction from flat DEM text on 10 fixed real records per basis.

Build per-shot second-pass graphs with the public PyMatching Python API. Score paths using
a fixed likelihood graph. Compare all 51-vote counts and both final decisions with the C++ run.
"""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import re

import numpy as np
import pymatching

from check import probability_draw
from data import HARMONY, inputs


def parse(text, basis):
    rates, labels, coordinates = defaultdict(list), {}, {}
    for line in text.splitlines():
        if line.startswith('detector('):
            c, vertex = line.removeprefix('detector(').split(') D')
            coordinates[int(vertex)]=tuple(map(float,c.split(',')))
        elif line.startswith('error('):
            prob, targets=line[6:].split(') ')
            keys=[]
            for part in targets.split(' ^ '):
                tokens=part.split()
                vs=tuple(sorted(int(t[1:]) for t in tokens if t.startswith('D')))
                logical=int('L0' in tokens)
                if labels.setdefault(vs,logical)!=logical: raise ValueError('Conflicting observable')
                keys.append(vs)
            rates[tuple(sorted(keys))].append(float(prob))
        elif line.strip():
            raise ValueError(line)
    columns=sorted(v for v,(x,y,t,*_) in coordinates.items() if t==30 or int(x)%2==(basis=='X'))
    mapping={v:i for i,v in enumerate(columns)}
    edges=sorted(labels)
    eid={e:i for i,e in enumerate(edges)}
    def marginal(ps):
        # Separate from the main script's log/expm1 accumulator.
        return float((1-np.prod(1-2*np.asarray(ps,dtype=np.longdouble)))/2)
    full=[(e,eid[e],labels[e],marginal(rates[e,])) for e in edges]
    links=[]
    projected=defaultdict(list)
    for es,ps in rates.items():
        if len(es)>1:
            [a,b]=es; links.append((eid[a],eid[b],marginal(ps)))
        kept=[e for e in es if all(v in mapping for v in e)]
        assert len(kept)<=1
        if kept: projected[kept[0]].extend(ps)
    half=[(tuple(mapping[v] for v in e),eid[e],labels[e],marginal(projected[e])) for e in sorted(projected)]
    return full,links,half,columns


def graph_from(edges,costs):
    m=pymatching.Matching()
    for (ends,original_id,logical,p),w in zip(edges,costs):
        if len(ends)==1: m.add_boundary_edge(ends[0],weight=w)
        else: m.add_edge(*ends,weight=w)
    return m


def chosen(m,syndrome,ids):
    out=[]
    for a,b in m.decode_to_edges_array(syndrome):
        edge=(a,) if b<0 else tuple(sorted((a,b)))
        out.append(ids[edge])
    return out


def decode(edges,links,shots):
    edge_ids={row[0]:i for i,row in enumerate(edges)}
    p=[row[3] for row in edges]
    marginal=p.copy()
    edg=pymatching.Matching()
    odds=[math.log((1-x)/x) for x in p]
    for idx,w in enumerate(odds):
        edg.add_boundary_edge(idx,weight=w)
    for a,b,joint in links:
        edg.add_edge(a,b,weight=math.log((1-joint)/joint))
        marginal[a]+=joint; marginal[b]+=joint
    votes=np.zeros(len(shots),dtype=int)
    best=np.full(len(shots),np.inf)
    predictions=np.zeros(len(shots),dtype=int)
    for member in range(51):
        if links:
            first=graph_from(edges,[-math.log(row[3]*probability_draw(member,1,row[1],1.0))
                                    for row in edges])
        weights=[-math.log(row[3]*probability_draw(member,2,row[1],.8)) for row in edges]
        second=graph_from(edges,weights)
        rules=defaultdict(list)
        for a,b,pair in links:
            for s,t in [(a,b),(b,a)]:
                k=(edges[s][1]<<32)|edges[t][1]
                cond=pair/marginal[s]*probability_draw(member,3,k,.5)
                rules[s].append((t,-math.log(cond)))
        def replace(i,w):
            endpoints=edges[i][0]
            if len(endpoints)==1:
                second.add_boundary_edge(endpoints[0],weight=w,merge_strategy='replace')
            else:
                second.add_edge(*endpoints,weight=w,merge_strategy='replace')
        for k,syndrome in enumerate(shots):
            changes={}
            if links:
                for edge in chosen(first,syndrome,edge_ids):
                    for other,value in rules[edge]:
                        if value<changes.get(other,weights[other]):
                            changes[other]=value
                for i,w in changes.items(): replace(i,w)
            correction=chosen(second,syndrome,edge_ids)
            logical=sum(edges[i][2] for i in correction)%2
            if links:
                error_bits=np.zeros(len(edges),dtype=np.uint8)
                error_bits[correction]=1
                _,score=edg.decode(error_bits,return_weight=True)
            else:
                score=sum(odds[i] for i in correction)
            for i in changes: replace(i,weights[i])
            votes[k]+=logical
            if score<best[k]:
                best[k]=score;predictions[k]=logical
    return np.stack([predictions,votes>=26,votes],axis=1)


def main(directory):
    data=inputs()
    # Same two indices in each preparation block, chosen without decoding the records.
    indices=np.array([5000*k+i for k in range(5) for i in (317,4093)])
    results={}
    for basis in ['X','Z']:
        cfg=f'd7_at_q6_7/{basis}/r30'
        text=data[f'{cfg}/decoding_results/{HARMONY}/error_model.dem'].decode()
        full,links,half,columns=parse(text,basis)
        raw=np.frombuffer(data[cfg+'/detection_events.b8'],np.uint8).reshape(50000,-1)
        shots=np.unpackbits(raw[25000+indices],axis=1,bitorder='little')
        for arm,edges,joints,bits in [('full',full,links,shots),('projected',half,[],shots[:,columns])]:
            actual=decode(edges,joints,bits)
            target=np.fromfile(directory/f'{basis}-{arm}.b8',np.uint8).reshape(-1,3)[indices]
            np.testing.assert_array_equal(actual,target)
            print(basis,arm,'likelihood, vote, number of votes match on all',len(indices),'shots',flush=True)
        results[basis]=dict(archive_rows_one_based=(25001+indices).tolist(),members=51,
                            exact_match_full_and_projected=True)
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path);p.add_argument('--save',type=Path)
    a=p.parse_args()
    out=json.dumps(main(a.directory),indent=2)
    print(out)
    if a.save:a.save.write_text(out+'\n')
