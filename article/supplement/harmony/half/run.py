"""Run both paired experimental ensembles on the two distance-seven files."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import platform
import subprocess
import numpy as np
import pymatching
import stim

from data import HERE, config_names, digest, inputs, metrics, model_and_graphs, observations, packed_input


def write_graph(path, spec):
    nodes, edges, links = spec
    with path.open('w') as f:
        print(nodes,len(edges),len(links),file=f)
        for e in edges:
            print(*e,file=f)
        for pair in links:
            print(*pair,file=f)


def run(binary, out, configs, n=None, members=51):
    data = inputs()
    reports = {}
    out.mkdir(exist_ok=True,parents=True)
    for config in config_names(data):
        if config not in configs:
            continue
        print(config,flush=True)
        model, _, keep, full, half, graph_stats = model_and_graphs(data,config)
        raw = packed_input(data,config,model.num_detectors)
        indices = np.arange(len(raw)) if n is None else np.linspace(0,len(raw)-1,n,dtype=int)
        raw = np.ascontiguousarray(raw[indices])
        truth = observations(data,config,'truth')[indices]
        google = observations(data,config,'harmony')[indices]
        tag = config.split('/')[1]
        with TemporaryDirectory() as temp:
            tmp = Path(temp)
            write_graph(tmp/'full.graph',full)
            write_graph(tmp/'half.graph',half)
            (tmp/'columns').write_text(' '.join(map(str,keep.tolist())))
            raw.tofile(tmp/'shots')
            subprocess.run(list(map(str,[binary,tmp/'full.graph',tmp/'half.graph',tmp/'shots',
                                   tmp/'columns',members,out/tag])),check=True)
        preds, timings = {}, {}
        for arm in ('full','projected'):
            base = out/(tag+'-'+arm)
            values = np.fromfile(base.with_suffix('.b8'),np.uint8).reshape(len(truth),3)
            model_best,vote,count = values.T
            if count.max()>members or not np.array_equal(vote,(count>members/2).astype(np.uint8)):
                raise ValueError('Member votes are inconsistent')
            if np.any(((count==0) & (model_best!=0)) | ((count==members) & (model_best!=1))):
                raise ValueError('Pooling methods disagree on a unanimous vote')
            preds[arm+'_likelihood']=model_best
            preds[arm+'_vote']=vote
            ns = base.with_suffix('.ns').read_text().splitlines()
            extract,finish = map(int,ns[0].split())
            member_times = list(map(int,ns[1:]))
            if len(member_times)!=members or min(member_times)<=0:
                raise ValueError('Incomplete timing series')
            timings[arm] = dict(extract_ns=extract, finalize_ns=finish, member_ns=member_times,
                                online_seconds=(extract+finish+sum(member_times))*1e-9)
        preds['google_harmony_archived']=google
        reports[config] = dict(graph=graph_stats, n=len(raw), errors={
            name:int(np.count_nonzero(p!=truth)) for name,p in preds.items()},
            errors_by_preparation={name:[int(np.count_nonzero((p!=truth)[indices//5000==k]))
                                         for k in range(5)] for name,p in preds.items()},
            prediction_sha256={name:digest(p.tobytes()) for name,p in preds.items()},
            truth_sha256=digest(truth.tobytes()), paired={
                'full_vs_projected_likelihood':metrics(preds['full_likelihood'],preds['projected_likelihood'],truth),
                'full_vs_projected_vote':metrics(preds['full_vote'],preds['projected_vote'],truth),
                'google_vs_full_likelihood':metrics(google,preds['full_likelihood'],truth),
                'google_vs_projected_likelihood':metrics(google,preds['projected_likelihood'],truth)},
            online_timing=timings, time_saved_pct=100*(1-timings['projected']['online_seconds']/
                                                      timings['full']['online_seconds']))
        print(json.dumps({k:v for k,v in reports[config].items() if k in ('errors','time_saved_pct')}),flush=True)
        with (out/'ensemble_results.tmp').open('w') as f:
            json.dump(dict(archive_doi='10.5281/zenodo.13273331',seed=20261208,members=members,
                      rows='one-based 25001..50000' if n is None else f'{n} evenly spaced rows in 25001..50000',
                      os=platform.platform(),machine=platform.machine(),python=platform.python_version(),
                      numpy=np.__version__,stim=stim.__version__,pymatching=pymatching.__version__,
                      compiler=subprocess.check_output(['c++','--version'],text=True).splitlines()[0],
                      records=reports),f,indent=2)
            f.write('\n')
        (out/'ensemble_results.tmp').replace(out/'ensemble_results.json')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--shots',type=int,help='Subsample equal-spaced held-out rows for a quick smoke run')
    parser.add_argument('--members',type=int,default=51)
    parser.add_argument('--basis',choices=['X','Z'],nargs='+',default=['Z','X'])
    args=parser.parse_args()
    if args.shots is not None and not 0<args.shots<=25000:
        parser.error('Shot count must be between 1 and 25000')
    if not 0<args.members<=255 or args.members%2==0:
        parser.error('Expected an odd ensemble size at most 255')
    run(args.binary.resolve(),args.out.resolve(),[f'd7_at_q6_7/{b}/r30' for b in args.basis],
        args.shots,args.members)
