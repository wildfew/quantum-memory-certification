"""Independently project flat Stim instructions and decode preselected Willow shots in Python."""

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pymatching
from data import HARMONY, inputs
from partial import BASES, CASES, configuration


def parse_original(text):
    events, coords, flags = [], {}, {}
    for line in text.splitlines():
        if line.startswith("detector("):
            values, v = line[9:].split(") D")
            coords[int(v)] = tuple(map(float, values.split(",")))
        elif line.startswith("error("):
            value, rest = line[6:].split(") ")
            comps = []
            for term in rest.split(" ^ "):
                bits = term.split()
                nodes = tuple(sorted(int(t[1:]) for t in bits if t.startswith("D")))
                lab = int("L0" in bits)
                if flags.setdefault(nodes, lab) != lab:
                    raise ValueError("Unstable logical flag")
                comps.append((nodes, lab))
            events.append((float(value), comps))
        elif line.strip():
            raise ValueError(line)
    return events, coords, {e: i for i, e in enumerate(sorted(flags))}


def projected_reference(parsed, dropped):
    original, coords, full_id = parsed
    columns = sorted(set(coords) - dropped)
    dense = {v: i for i, v in enumerate(columns)}
    grouped = defaultdict(list)
    for p, components in original:
        visible = []
        for e, flag in components:
            k = tuple(v for v in e if v not in dropped)
            if k:
                visible.append((k, flag))
            elif flag:
                raise ValueError("An invisible event flips the logical bit")
        if visible:
            grouped[tuple(sorted(visible))].append(p)

    def parity(rate):
        return (1 - math.prod(1 - 2 * p for p in rate)) / 2

    singles = sorted(k[0] for k in grouped if len(k) == 1)
    ids = {e: i for i, (e, flag) in enumerate(singles)}
    edges = []
    for e, flag in singles:
        stable = full_id.get(e, len(full_id) + e[0])
        ends = tuple(dense[v] for v in e)
        edges.append((ends, stable, flag, parity(grouped[(e, flag),])))
    joints = sorted(
        (ids[k[0][0]], ids[k[1][0]], parity(ps))
        for k, ps in grouped.items()
        if len(k) == 2
    )
    return edges, joints, columns


def verify_file(file, edges, pairs, columns):
    it = iter(file.read_text().splitlines())
    assert list(map(int, next(it).split())) == [len(columns), len(edges), len(pairs)]
    max_error = 0.0
    for ends, stable, flag, p in edges:
        u, v, label, rate, offset = next(it).split()
        assert (int(u), int(v), int(label), int(offset)) == (
            ends[0],
            ends[1] if len(ends) > 1 else -1,
            flag,
            stable,
        )
        max_error = max(max_error, abs(float(rate) - p))
    for a, b, p in pairs:
        x, y, rate = next(it).split()
        assert (a, b) == (int(x), int(y))
        max_error = max(max_error, abs(float(rate) - p))
    assert next(it, None) is None and max_error < 2e-14
    return {
        "edges": len(edges),
        "pairs": len(pairs),
        "max_probability_difference": max_error,
    }


MASK = (1 << 64) - 1


def splitmix(v):
    v = (v + 0x9E3779B97F4A7C15) & MASK
    v = ((v ^ (v >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    v = ((v ^ (v >> 27)) * 0x94D049BB133111EB) & MASK
    return v ^ (v >> 31)


def probability_draw(member, phase, edge, alpha):
    k = 20261208 ^ splitmix(member) ^ splitmix(128 + phase) ^ splitmix(256 + edge)
    uniform = ((splitmix(k) >> 12) + 0.5) / (1 << 52)
    return (1 - alpha) + 2 * alpha * uniform


def graph_from(edges, costs):
    m = pymatching.Matching()
    for (ends, original_id, logical, p), w in zip(edges, costs):
        if len(ends) == 1:
            m.add_boundary_edge(ends[0], weight=w)
        else:
            m.add_edge(*ends, weight=w)
    return m


def chosen(m, syndrome, ids):
    out = []
    for a, b in m.decode_to_edges_array(syndrome):
        edge = (a,) if b < 0 else tuple(sorted((a, b)))
        out.append(ids[edge])
    return out


def decode(edges, links, shots):
    edge_ids = {row[0]: i for i, row in enumerate(edges)}
    p = [row[3] for row in edges]
    marginal = p.copy()
    edg = pymatching.Matching()
    odds = [math.log((1 - x) / x) for x in p]
    for idx, w in enumerate(odds):
        edg.add_boundary_edge(idx, weight=w)
    for a, b, joint in links:
        edg.add_edge(a, b, weight=math.log((1 - joint) / joint))
        marginal[a] += joint
        marginal[b] += joint
    votes = np.zeros(len(shots), dtype=int)
    best = np.full(len(shots), np.inf)
    predictions = np.zeros(len(shots), dtype=int)
    for member in range(51):
        if links:
            first = graph_from(
                edges,
                [
                    -math.log(row[3] * probability_draw(member, 1, row[1], 1.0))
                    for row in edges
                ],
            )
        weights = [
            -math.log(row[3] * probability_draw(member, 2, row[1], 0.8))
            for row in edges
        ]
        second = graph_from(edges, weights)
        rules = defaultdict(list)
        for a, b, pair in links:
            for s, t in [(a, b), (b, a)]:
                k = (edges[s][1] << 32) | edges[t][1]
                cond = pair / marginal[s] * probability_draw(member, 3, k, 0.5)
                rules[s].append((t, -math.log(cond)))

        def replace(graph, i, w):
            endpoints = edges[i][0]
            if len(endpoints) == 1:
                graph.add_boundary_edge(
                    endpoints[0], weight=w, merge_strategy="replace"
                )
            else:
                graph.add_edge(*endpoints, weight=w, merge_strategy="replace")

        for k, syndrome in enumerate(shots):
            changes = {}
            if links:
                for edge in chosen(first, syndrome, edge_ids):
                    for other, value in rules[edge]:
                        if value < changes.get(other, weights[other]):
                            changes[other] = value
                for i, w in changes.items():
                    replace(second, i, w)
            correction = chosen(second, syndrome, edge_ids)
            logical = sum(edges[i][2] for i in correction) % 2
            if links:
                error_bits = np.zeros(len(edges), dtype=np.uint8)
                error_bits[correction] = 1
                _, score = edg.decode(error_bits, return_weight=True)
            else:
                score = sum(odds[i] for i in correction)
            for i in changes:
                replace(second, i, weights[i])
            votes[k] += logical
            if score < best[k]:
                best[k] = score
                predictions[k] = logical
    return np.stack([predictions, votes >= 26, votes], axis=1)


FIVE = np.array([357, 5411, 11733, 16989, 24217])
SPOT_CHECK = ("sites10", "late20", "randA30", "randB10")


def independent(work, results, requested=None, early=False):
    offset = 0 if early else 25000
    suffix = "-early.json" if early else ".json"
    data = inputs()
    path = results / "independent"
    path.mkdir(exist_ok=True, parents=True)
    for b in BASES:
        cfg = configuration(b)
        parsed = parse_original(
            data[f"{cfg}/decoding_results/{HARMONY}/error_model.dem"].decode()
        )
        masks = json.loads((results / "masks" / (b + ".json")).read_text())["cases"]
        raw = np.frombuffer(data[cfg + "/detection_events.b8"], np.uint8).reshape(
            50000, -1
        )
        shots = np.unpackbits(raw[offset + FIVE], axis=1, bitorder="little")
        verified = {}
        for case in CASES:
            dropped = set(masks[case]["removed"])
            if any(
                parsed[1][i][2] == 30 or int(parsed[1][i][0]) % 2 == (b == "X")
                for i in dropped
            ):
                raise ValueError("A primary detector was removed")
            edges, pairs, cols = projected_reference(parsed, dropped)
            assert (
                list(map(int, (work / b / (case + ".columns")).read_text().split()))
                == cols
            )
            verified[case] = verify_file(
                work / b / (case + ".graph"), edges, pairs, cols
            )
            if case in (requested if requested is not None else SPOT_CHECK):
                values = decode(edges, pairs, shots[:, cols])
                record = {
                    "rows_one_based": (offset + 1 + FIVE).tolist(),
                    "likelihood_vote_count": values.tolist(),
                }
                (path / (b + "-" + case + suffix)).write_text(
                    json.dumps(record, indent=2) + "\n"
                )
                print("independently decoded", b, case, flush=True)
        (path / (b + "-models.json")).write_text(json.dumps(verified, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("results", type=Path)
    p.add_argument("--cases", nargs="+", choices=CASES)
    p.add_argument("--early", action="store_true")
    a = p.parse_args()
    independent(a.work, a.results, a.cases, a.early)
