"""Replay the released predictions and test the native PyMatching two-pass control."""
import json
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np
import pymatching

from data import (GOOGLE_SINGLE, HELDOUT, HERE, config_names, digest, inputs, metrics,
                  model_and_graphs, observations, packed_input, project)

SINGLE_HASHES = (
    'e9884675239b2c40f3f05dfd9fc164b78b93adf6a516ae6a598e0014e5dae697',
    'da42d801eae407409b44ed14305610f7a0b8e814f1faba8fcca8820bce9522e2',
    'ee188b3f4ce97dd446e9e277c9f0b4bd19d5448bee040f72233a0f9eb28ecc75',
    'f207734cbeb6b94642bd48f3c168b9c4b1d2e1452b7c37b8f6b79c797ea76ac2',
    '0f4815cc91c88ffc83a23d3503d965718cc376d431057d5b1b1a0c21d8fa03f4',
    '107cc7a98a9a64e323d10a1539c93878b235e326dcd1d7e422ae6d20a7a1892e')


def decode(model, shots, corr):
    graph = pymatching.Matching.from_detector_error_model(model, enable_correlations=corr)
    return graph.decode_batch(shots, bit_packed_shots=True, bit_packed_predictions=True,
                              enable_correlations=corr)[:,0]


def main(dest):
    data = inputs()
    results = {}
    with ZipFile(HERE/'google_single_predictions.zip') as archive:
        configs = config_names(data)
        if len(configs) != len(SINGLE_HASHES):
            raise ValueError('Unexpected number of configurations')
        for config, pinned in zip(configs,SINGLE_HASHES):
            full, half, keep, _, _, stats = model_and_graphs(data, config)
            raw = packed_input(data, config, full.num_detectors)
            kept = project(raw, full.num_detectors, keep)
            truth = observations(data, config, 'truth')
            archived_single = archive.read(config+'/decoding_results/'+GOOGLE_SINGLE+'/obs_flips_predicted.b8')
            if digest(archived_single) != pinned:
                raise ValueError('Released single-matcher predictions changed')
            pred = {'google_harmony': observations(data,config,'harmony'),
                    'google_single': np.frombuffer(archived_single,np.uint8)[HELDOUT],
                    'pymatching_correlated_full': decode(full,raw,True),
                    'pymatching_correlated_projected': decode(half,kept,True),
                    'pymatching_ordinary_projected': decode(half,kept,False)}
            if not np.array_equal(pred['pymatching_correlated_projected'],pred['pymatching_ordinary_projected']):
                raise ValueError('Correlated setting changed a graph without any hyperedges')
            err = {k:int(np.count_nonzero(v!=truth)) for k,v in pred.items()}
            results[config] = dict(shots=len(truth), graph=stats, errors=err,
                  prediction_sha256={k:digest(v.tobytes()) for k,v in pred.items()},
                  google_vs_pymatching_single=metrics(pred['google_single'],pred['pymatching_correlated_full'],truth),
                  full_vs_projected=metrics(pred['pymatching_correlated_full'],pred['pymatching_correlated_projected'],truth))
            print(config,err,flush=True)
    dest.write_text(json.dumps(results,indent=2)+'\n')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
