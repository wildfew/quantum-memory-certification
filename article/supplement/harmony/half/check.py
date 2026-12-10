"""Independent exhaustive micro-model oracle, raw-score replay, and sub-sampled rerun."""
import argparse
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import math
import subprocess
import numpy as np

from data import HERE, inputs, metrics, observations
from run import write_graph


MASK = (1<<64)-1

def splitmix(v):
    v = (v+0x9e3779b97f4a7c15)&MASK
    v = ((v^(v>>30))*0xbf58476d1ce4e5b9)&MASK
    v = ((v^(v>>27))*0x94d049bb133111eb)&MASK
    return v^(v>>31)


def probability_draw(member, phase, edge, alpha):
    k=20261208 ^ splitmix(member) ^ splitmix(128+phase) ^ splitmix(256+edge)
    uniform=((splitmix(k)>>12)+.5)/(1<<52)
    return (1-alpha)+2*alpha*uniform


def possibilities(spec):
    nodes,edges,pairs=spec
    outcomes=[[] for _ in range(1<<nodes)]
    for used in product((False,True),repeat=len(edges)):
        syndrome=0
        for on,(u,v,_,_,_) in zip(used,edges):
            if on:
                syndrome ^= 1<<u
                if v>=0: syndrome ^= 1<<v
        outcomes[syndrome].append(tuple(i for i,on in enumerate(used) if on))
    # Enumerate every joint and standalone mechanism, including cancellations.
    fault_types=[(1<<i,e[3]) for i,e in enumerate(edges)]
    fault_types += [((1<<a)^(1<<b),p) for a,b,p in pairs]
    best={0:0.}
    for delta,p in fault_types:
        updated=best.copy()
        for mask,old in best.items():
            total=old+math.log((1-p)/p)
            new=mask^delta
            updated[new]=min(total,updated.get(new,math.inf))
        best=updated
    return outcomes,best


def brute_predictions(spec,members,syndromes):
    _,edges,pairs=spec
    outcomes,unperturbed_cost=possibilities(spec)
    marginal=[e[3] for e in edges]
    for a,b,p in pairs:
        marginal[a]+=p
        marginal[b]+=p
    predictions=[[] for _ in syndromes]
    for j in range(members):
        first=[-math.log(p*probability_draw(j,1,k,1)) for _,_,_,p,k in edges]
        second=[p*probability_draw(j,2,k,.8) for _,_,_,p,k in edges]
        for i,syndrome in enumerate(syndromes):
            options=outcomes[syndrome]
            p2=second.copy()
            if pairs:
                initial=min(options,key=lambda entry:sum(first[e] for e in entry))
                for a,b,p in pairs:
                    for source,target in ((a,b),(b,a)):
                        if source in initial:
                            k=(edges[source][4]<<32) | edges[target][4]
                            implied=p/marginal[source]*probability_draw(j,3,k,.5)
                            p2[target]=max(p2[target],implied)
            selected=min(options,key=lambda entry:-sum(math.log(p2[e]) for e in entry))
            pred=sum(edges[e][2] for e in selected)%2
            cost=unperturbed_cost[sum(1<<e for e in selected)]
            predictions[i].append((pred,cost))
    result=[]
    for shots in predictions:
        votes=sum(bit for bit,cost in shots)
        best=min(shots,key=lambda pair:pair[1])[0]
        result.append((best,int(votes>members/2),votes))
    return np.array(result,dtype=np.uint8)


def oracle(binary):
    # Two three-edge chains, separate measurement sectors with a shared fault prior.
    full=(4,[(0,-1,0,.013,0),(0,1,1,.012,1),(1,-1,0,.014,2),
             (2,-1,0,.0125,3),(2,3,0,.017,4),(3,-1,0,.011,5)],
          [(0,3,.007),(0,4,.004),(1,4,.009),(1,5,.008),(2,5,.007),(2,3,.005)])
    half_edges=[]
    for i,e in enumerate(full[1][:3]):
        ps=[e[3]]+[p for a,b,p in full[2] if i in (a,b)]
        marginal=(1-math.prod(1-2*p for p in ps))/2
        half_edges.append((*e[:3],marginal,e[4]))
    half=(2,half_edges,[])
    with TemporaryDirectory() as t:
        root=Path(t)
        write_graph(root/'full',full);write_graph(root/'half',half)
        (root/'columns').write_text('0 1')
        (root/'bits').write_bytes(bytes(range(16)))
        subprocess.run(list(map(str,[binary,root/'full',root/'half',root/'bits',
                               root/'columns',51,root/'pred'])),check=True,capture_output=True)
        for name,model,shots in [('full',full,range(16)),('projected',half,[i&3 for i in range(16)])]:
            pred=np.fromfile(root/f'pred-{name}.b8',np.uint8).reshape(16,3)
            correct=brute_predictions(model,51,shots)
            np.testing.assert_array_equal(pred,correct)
        return dict(all_syndromes=16, members=51, checked=['minimum prior cost','majority vote','vote count'],
                    exact_on_both_arms=True)


def scored(directory,subsample=None):
    expected=json.loads((directory/'ensemble_results.json').read_text())
    original=inputs()
    output={}
    if len(expected['records'])!=2:
        raise ValueError('Both X and Z files are required')
    for config,row in expected['records'].items():
        basis=config.split('/')[1]
        label=observations(original,config,'truth')
        archived=observations(original,config,'harmony')
        n=row['n']
        assert n==25000 and expected['members']==51
        pred={'google_harmony_archived':archived}
        elapsed={}
        for arm in ('full','projected'):
            raw=np.fromfile(directory/f'{basis}-{arm}.b8',np.uint8).reshape(n,3)
            assert np.all(raw[:,0]<=1) and np.all(raw[:,2]<=51)
            np.testing.assert_array_equal(raw[:,1],raw[:,2]>=26)
            pred[arm+'_likelihood']=raw[:,0]
            pred[arm+'_vote']=raw[:,1]
            times=[int(x) for x in (directory/f'{basis}-{arm}.ns').read_text().split()]
            stored=row['online_timing'][arm]
            assert [stored['extract_ns'],stored['finalize_ns'],*stored['member_ns']]==times
            assert len(times)==53 and min(times)>0
            elapsed[arm]=sum(times)/1e9
            assert math.isclose(elapsed[arm],stored['online_seconds'],abs_tol=1e-10)
            if subsample:
                mini=np.fromfile(subsample/f'{basis}-{arm}.b8',np.uint8).reshape(-1,3)
                indices=np.linspace(0,n-1,len(mini),dtype=int)
                np.testing.assert_array_equal(raw[indices],mini)
        saved=100*(1-elapsed['projected']/elapsed['full'])
        assert math.isclose(saved,row['time_saved_pct'],abs_tol=1e-10)
        for name,bits in pred.items():
            wrong=np.logical_xor(bits,label).reshape(5,5000).sum(axis=1)
            assert int(wrong.sum())==row['errors'][name]
            assert list(wrong)==row['errors_by_preparation'][name]
        for a,b,k in [('full_likelihood','projected_likelihood','full_vs_projected_likelihood'),
                      ('full_vote','projected_vote','full_vs_projected_vote'),
                      ('google_harmony_archived','full_likelihood','google_vs_full_likelihood'),
                      ('google_harmony_archived','projected_likelihood','google_vs_projected_likelihood')]:
            observed=np.bincount((pred[a]^label)*2+(pred[b]^label),minlength=4)
            reference=row['paired'][k]
            assert list(observed)==[reference[x] for x in ['both_right','second_only_wrong',
                                                           'first_only_wrong','both_wrong']]
        output[basis]=dict(rescored_all_shots=n,
                           repeat_subset_matched=len(mini) if subsample else 0,
                           independent_timing_arithmetic=True)
    return output


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('binary',type=Path,nargs='?',help='Compiled ensemble used by the exhaustive toy-model check')
    p.add_argument('--results',type=Path)
    p.add_argument('--repeat',type=Path)
    p.add_argument('--save',type=Path)
    args=p.parse_args()
    if args.binary is None and args.results is None:
        p.error('Supply a decoder binary or archived outputs with --results')
    if args.repeat is not None and args.results is None:
        p.error('--repeat requires --results')
    results={}
    if args.binary is not None:
        results['brute_force_oracle']=oracle(args.binary.resolve())
    if args.results: results['willow']=scored(args.results,args.repeat)
    text=json.dumps(results,indent=2)
    print(text)
    if args.save: args.save.write_text(text+'\n')
