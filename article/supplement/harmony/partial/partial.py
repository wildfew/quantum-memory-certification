"""Freeze nested ancillary-detector masks, then marginalize the full decomposed Willow model."""

import json
import math
from collections import defaultdict

import numpy as np
from data import model_and_graphs, packed_input, xor_probability

FAMILIES = ("sites", "late", "randA", "randB")
COUNTS = {10: 70, 20: 139, 30: 209}
CASES = ["full"] + [f"{family}{rate}" for rate in COUNTS for family in FAMILIES]
BASES = ("X", "Z")


def configuration(basis):
    return f"d7_at_q6_7/{basis}/r30"


def endpoints(edge):
    return edge[:1] if edge[1] < 0 else edge[:2]


def writing_graph(path, spec):
    width, edges, links = spec
    with path.open("w") as f:
        print(width, len(edges), len(links), file=f)
        for e in edges:
            print(*e, file=f)
        for link in links:
            print(*link, file=f)


def orders(coords, protected, spec):
    auxiliary = set(coords).difference(protected)
    xyz = {v: tuple(map(int, coords[v][:3])) for v in auxiliary}
    canonical = sorted(auxiliary, key=lambda v: (xyz[v][2], xyz[v][0], xyz[v][1]))
    by_site = defaultdict(list)
    for v in canonical:
        by_site[xyz[v][:2]].append(v)
    if (
        len(auxiliary) != 696
        or len(by_site) != 24
        or {len(a) for a in by_site.values()} != {29}
    ):
        raise ValueError("Unexpected auxiliary space-time geometry")
    coupling = defaultdict(float)
    _, edges, pairs = spec
    for a, b, p in pairs:
        aux_edges = [e for e in (edges[a], edges[b]) if e[0] in auxiliary]
        if len(aux_edges) != 1:
            raise ValueError("Expected a single auxiliary component per coupled event")
        for v in endpoints(aux_edges[0]):
            coupling[v] += p

    def site_score(site):
        return math.fsum(coupling[v] for v in by_site[site]) / len(by_site[site])

    sites = sorted(by_site, key=lambda site: (site_score(site), site))
    site_mask = [v for site in sites for v in by_site[site]]
    site_ids = sorted(by_site)
    perm = np.random.default_rng(20261209).permutation(len(site_ids))
    tie_rank = {site_ids[int(index)]: rank for rank, index in enumerate(perm)}
    late = sorted(auxiliary, key=lambda v: (-xyz[v][2], tie_rank[xyz[v][:2]]))
    result = {"sites": site_mask, "late": late}
    for name, seed in [("randA", 1729), ("randB", 8675309)]:
        result[name] = np.random.default_rng(seed).permutation(canonical).tolist()
    if any(len(v) != 696 or set(v) != auxiliary for v in result.values()):
        raise ValueError("Incomplete or overlapping ranking")
    return result, [[*s, site_score(s)] for s in sites]


def marginalized(full, visible):
    _, edges, pairs = full
    dense = {v: i for i, v in enumerate(visible)}
    labels = {}
    source_id = {endpoints(e): e[4] for e in edges}
    single_rates = defaultdict(list)
    joint_rates = defaultdict(list)
    projected = []
    invisible = 0
    for e in edges:
        support = tuple(v for v in endpoints(e) if v in dense)
        projected.append(support)
        if support:
            if labels.setdefault(support, e[2]) != e[2]:
                raise ValueError(
                    "Projected components carry conflicting logical labels"
                )
            single_rates[support].append(e[3])
        elif e[2]:
            raise ValueError("A deleted component carries the logical observable")
        else:
            invisible += 1
    for a, b, p in pairs:
        x, y = projected[a], projected[b]
        if x and y:
            if x == y or set(x).intersection(y):
                raise ValueError("Projected coupled components overlap")
            joint_rates[tuple(sorted((x, y)))].append(p)
        elif x or y:
            single_rates[x or y].append(p)
        else:
            raise ValueError("The protected side of a coupled event vanished")

    def combined(probs):
        return probs[0] if len(probs) == 1 else xor_probability(probs)

    edge_list = sorted(single_rates)
    edge_id = {key: i for i, key in enumerate(edge_list)}
    result_edges = []
    for key in edge_list:
        if key not in source_id and len(key) != 1:
            raise ValueError("Unexpected new non-boundary edge under detector deletion")
        original = source_id.get(key, len(edges) + key[0])
        result_edges.append(
            (
                dense[key[0]],
                dense[key[1]] if len(key) == 2 else -1,
                labels[key],
                combined(single_rates[key]),
                original,
            )
        )
    if len({e[4] for e in result_edges}) != len(result_edges):
        raise ValueError("Colliding random-number keys")
    result_pairs = [
        (edge_id[a], edge_id[b], combined(ps))
        for (a, b), ps in sorted(joint_rates.items())
    ]
    return (len(visible), result_edges, result_pairs), invisible


def prepare(data, basis, path):
    path.mkdir(parents=True, exist_ok=True)
    config = configuration(basis)
    model, _, protected, full, half, _ = model_and_graphs(data, config)
    width = model.num_detectors
    mask_order, site_scores = orders(
        model.get_detector_coordinates(), set(protected), full
    )
    raw = packed_input(data, config, width)
    targets = {"full": []}
    for rate, count in COUNTS.items():
        targets.update(
            {f"{name}{rate}": order[:count] for name, order in mask_order.items()}
        )
    protected_set = set(protected.tolist())
    if marginalized(full, list(range(width)))[0] != full:
        raise ValueError("Marginalized identity differs from the full graph")
    half_check, _ = marginalized(full, sorted(protected_set))
    if (
        half_check[:1] != half[:1]
        or half_check[2] != half[2]
        or len(half_check[1]) != len(half[1])
    ):
        raise ValueError("Full auxiliary deletion failed the earlier endpoint check")
    for a, b in zip(half_check[1], half[1]):
        if (
            a[:3] != b[:3]
            or a[4] != b[4]
            or not math.isclose(a[3], b[3], abs_tol=1e-14)
        ):
            raise ValueError("Full auxiliary deletion failed the earlier edge check")
    details = {}
    for name, dropped in targets.items():
        dropped_set = set(dropped)
        if protected_set & dropped_set:
            raise ValueError("A protected bit was removed")
        keep = [v for v in range(width) if v not in dropped_set]
        spec, invisible = marginalized(full, keep)
        writing_graph(path / (name + ".graph"), spec)
        (path / (name + ".columns")).write_text(" ".join(map(str, keep)) + "\n")
        details[name] = {
            "removed": list(map(int, dropped)),
            "visible": len(keep),
            "edges": len(spec[1]),
            "coupled_pairs": len(spec[2]),
            "invisible_singles": invisible,
        }
    (path / "masks.json").write_text(
        json.dumps(
            {
                "basis": basis,
                "protected": sorted(protected_set),
                "auxiliary_sites_by_coupling": site_scores,
                "cases": details,
            },
            indent=2,
        )
        + "\n"
    )
    return raw


def subsets(basis):
    rng = np.random.default_rng(41991 + (basis == "Z"))
    order = [rng.permutation(5000) + 5000 * b for b in range(5)]
    selected = {"all": np.arange(25000)}
    for i in range(3):
        selected[f"pass{i}"] = np.sort(
            np.concatenate([p[i * 200 : (i + 1) * 200] for p in order])
        )
    selected["confirm"] = np.sort(np.concatenate([p[600:1600] for p in order]))
    all_timing = np.concatenate([v for k, v in selected.items() if k != "all"])
    if len(set(all_timing.tolist())) != 8000:
        raise ValueError("Timing samples overlap")
    return selected
