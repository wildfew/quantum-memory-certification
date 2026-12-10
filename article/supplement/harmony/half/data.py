"""Read and validate the public SI1000 Willow records, preserving the DEM decomposition."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import json
import math

import numpy as np
import stim


HERE = Path(__file__).resolve().parent
HARMONY = 'harmony_decoder_with_si1000_prior'
GOOGLE_SINGLE = 'correlated_matching_decoder_with_si1000_prior'
HELDOUT = slice(25_000, 50_000)
SUBSET = 'willow_subset.zip'
SOURCE_MANIFEST_SHA = '48878639e04613ca6e049efc5ba1d52f3bf7366090287830f69f6fca6397b395'


def digest(data):
    return sha256(data).hexdigest()


def source_archive():
    for p in (HERE.parent / 'inputs' / SUBSET, HERE / SUBSET):
        if p.is_file():
            return p
    raise FileNotFoundError('Expected ../inputs/willow_subset.zip or willow_subset.zip next to data.py')


def inputs():
    archive = ZipFile(source_archive())
    pinned = archive.read('inputs/source_manifest.json')
    if digest(pinned) != SOURCE_MANIFEST_SHA:
        raise ValueError('The subset manifest has changed')
    meta = json.loads(pinned)
    data = {}
    for path, record in meta['members'].items():
        raw = archive.read('inputs/' + path)
        if len(raw) != record['bytes'] or digest(raw) != record['sha256']:
            raise ValueError(path)
        data[path] = raw
    archive.close()
    return data


def config_names(data):
    return sorted(p.removesuffix('/metadata.json') for p in data if p.endswith('/metadata.json'))


def observations(data, config, kind):
    if kind == 'truth':
        name = 'obs_flips_actual.b8'
    else:
        name = 'decoding_results/' + HARMONY + '/obs_flips_predicted.b8'
    bits = np.frombuffer(data[config+'/'+name], dtype=np.uint8)
    if len(bits) != 50_000 or bits.max() > 1:
        raise ValueError('Expected one logical output per shot')
    return bits[HELDOUT]


def xor_probability(probs):
    return -0.5 * math.expm1(math.fsum(math.log1p(-2*p) for p in probs))


def model_and_graphs(data, config):
    base = config + '/decoding_results/' + HARMONY
    model = stim.DetectorErrorModel(data[base+'/error_model.dem'].decode())
    meta = json.loads(data[config+'/metadata.json'])
    if meta['shots'] != 50_000 or meta['rounds'] != 30 or model.num_observables != 1:
        raise ValueError('Unexpected Willow file layout')
    keep = sorted(i for i, (x, y, t, *_) in model.get_detector_coordinates().items()
                  if t == meta['rounds'] or int(x) % 2 == (meta['basis'] == 'X'))
    dense = {v: i for i, v in enumerate(keep)}
    singles, pairs, projected = defaultdict(list), defaultdict(list), defaultdict(list)
    edge_labels = {}
    counts = Counter()
    for event in model.flattened():
        if event.type != 'error':
            continue
        p, = event.args_copy()
        edges = []
        ends, label = [], 0
        for t in [*event.targets_copy(), None]:
            if t is None or t.is_separator():
                key = tuple(sorted(ends))
                if len(key) not in (1, 2) or len(set(key)) != len(key):
                    raise ValueError('Invalid graphlike component')
                if edge_labels.setdefault(key, label) != label:
                    raise ValueError('Parallel components carry different logical flags')
                edges.append(key)
                ends, label = [], 0
            elif t.is_relative_detector_id():
                ends.append(t.val)
            elif t.is_logical_observable_id() and t.val == 0:
                label ^= 1
            else:
                raise ValueError('Unexpected DEM target')
        kept = []
        for e in edges:
            n_kept = sum(v in dense for v in e)
            if n_kept not in (0, len(e)) or (n_kept == 0 and edge_labels[e]):
                raise ValueError('The claimed two-sector decomposition fails')
            if n_kept:
                kept.append(e)
        if len(edges) == 1:
            singles[edges[0]].append(p)
            counts['one_component'] += 1
        elif len(edges) == 2 and len(kept) == 1:
            pairs[tuple(sorted(edges))].append(p)
            counts['two_components_across_sectors'] += 1
        else:
            raise ValueError('A different within-sector or multi-edge correlation survives')
        if kept:
            projected[kept[0]].append(p)
        else:
            counts['invisible_after_projection'] += 1
    edge_list = sorted(edge_labels)
    if set(singles) != set(edge_list):
        raise ValueError('Each component must have a nonzero standalone rate')
    full_id = {e: i for i, e in enumerate(edge_list)}
    projected_model = stim.DetectorErrorModel()
    def edge_record(e, endpoints, probs):
        return (endpoints[0], endpoints[1] if len(endpoints) == 2 else -1,
                edge_labels[e], xor_probability(probs), full_id[e])
    full_edges = [edge_record(e, e, singles[e]) for e in edge_list]
    links = [(full_id[a], full_id[b], xor_probability(ps)) for (a,b), ps in sorted(pairs.items())]
    projected_edges = []
    for e, ps in sorted(projected.items()):
        ends = tuple(dense[v] for v in e)
        record = edge_record(e, ends, ps)
        projected_edges.append(record)
        targets = [stim.target_relative_detector_id(v) for v in ends]
        if edge_labels[e]:
            targets.append(stim.target_logical_observable_id(0))
        projected_model.append('error', record[3], targets)
    if projected_model.num_detectors != len(keep):
        raise ValueError('Missing detector after projection')
    stats = dict(counts, full_bits=model.num_detectors, retained_bits=len(keep),
                 full_edges=len(full_edges), retained_edges=len(projected_edges),
                 paired_mechanism_types=len(links), projected_multicomponent=0)
    full_spec = (model.num_detectors, full_edges, links)
    part_spec = (len(keep), projected_edges, [])
    return model, projected_model, np.asarray(keep), full_spec, part_spec, stats


def packed_input(data, config, width):
    return np.frombuffer(data[config+'/detection_events.b8'], dtype=np.uint8).reshape(
        50_000, (width+7)//8)[HELDOUT]


def project(shots, width, keep):
    bits = np.unpackbits(shots, axis=1, count=width, bitorder='little')
    return np.packbits(np.ascontiguousarray(bits[:,keep]), axis=1, bitorder='little')


def metrics(a, b, truth):
    x, y = a != truth, b != truth
    return dict(first_only_wrong=int(np.count_nonzero(x & ~y)),
                second_only_wrong=int(np.count_nonzero(y & ~x)),
                both_wrong=int(np.count_nonzero(x & y)),
                both_right=int(np.count_nonzero(~x & ~y)))
