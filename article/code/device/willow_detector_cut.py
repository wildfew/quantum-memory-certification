"""Test a logical parity decoder using only the 13,026 pooled detector parities.

The bound is conditional on the Willow manuscript's Theorem 4 law. A weighted
cut chooses a witness only. Integer arithmetic verifies which mechanisms its
decoder can flip and checks the final bound without trusting the cut solver.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as F
import json
from math import isqrt, log, prod
from pathlib import Path

import networkx as nx

DEVICE = Path(__file__).resolve().parent
from run_willow import binary_parity_inputs, config_rows, count_parities
from willow_intervals import alpha_per_tail, kl_enclosure
from willow_paths import verify_inputs

GRID = 10**12
LEFT, RIGHT = -1, -2


def lower_ticks(q):
    return max(0, min(GRID, q.numerator * GRID // q.denominator))


def ceiling_text(q, places):
    units = -(-q.numerator * 10**places // q.denominator)
    return f"{units // 10**places}.{units % 10**places:0{places}d}"


def certificate(row, counts, upper, lower, coupling):
    with localcontext() as ctx:
        ctx.prec = 60
        gamma = F((2 * coupling).exp().next_plus()) if coupling else F(1)
    odds_factor = gamma / (1 + gamma)
    if any(F(lower[c]) > odds_factor for c in counts.values()):
        raise ValueError("Low-fault branch excluded by a pooled parity")
    node_ticks = {
        q[0]: lower_ticks(1 - (1 + gamma) * F(upper[c])) for q, c in counts.items() if len(q) == 1
    }
    endpoint_pairs, edge_ticks = [], []
    for endpoints, logical in row["signatures"]:
        if len(endpoints) == 1:
            (v,) = endpoints
            pair = (v, RIGHT if logical else LEFT)
            tick = node_ticks[v]
        else:
            assert len(endpoints) == 2 and not logical, (
                "This witness requires a zero interior logical gauge"
            )
            a, b = pair = endpoints
            denom = 1 - (1 + 1 / gamma) * F(lower[counts[endpoints]])
            tick = max(node_ticks[a], node_ticks[b])
            if denom > 0:
                r = F(node_ticks[a] * node_ticks[b]) / denom
                tick = max(tick, min(GRID, isqrt(r.numerator // r.denominator)))
        endpoint_pairs.append(pair)
        edge_ticks.append(tick)

    # Nodes represent whole detector supports and edges their grouped subsets.
    # Arc costs only select a cover. Rounding them here does not affect its validity.
    def cost(tick):
        return round(-log(tick / GRID) * 1e8) if tick else 10**18

    g = nx.DiGraph()

    def inn(v):
        return (v, 0)

    def out(v):
        return (v, 1) if v >= 0 else (v, 0)

    for v, tick in node_ticks.items():
        g.add_edge(inn(v), out(v), capacity=cost(tick))
    for pair, tick in zip(endpoint_pairs, edge_ticks):
        a, b = pair
        for u, v in ((a, b), (b, a)):
            assert not g.has_edge(out(u), inn(v))
            g.add_edge(out(u), inn(v), capacity=cost(tick))
    _, (side0, side1) = nx.minimum_cut(g, inn(LEFT), inn(RIGHT))
    mask = {v for v in node_ticks if inn(v) in side1}
    paid_nodes = {v for v in node_ticks if inn(v) in side0 and out(v) in side1}
    cut_edges = {
        i for i, (a, b) in enumerate(endpoint_pairs) if (inn(a) in side0) != (inn(b) in side0)
    }
    paid_edges = {i for i in cut_edges if not (set(endpoint_pairs[i]) & paid_nodes)}
    for i in paid_edges:
        a, b = endpoint_pairs[i]
        assert (out(a) in side0 and inn(b) in side1) or (out(b) in side0 and inn(a) in side1)
    for (endpoints, logical), ids in zip(row["signatures"], row["group_members"]):
        for j in ids:
            raw_vertices, raw_logical = row["columns"][j]
            assert (
                logical == raw_logical
                and len(set(raw_vertices) & mask) % 2 == len(set(endpoints) & mask) % 2
            )
    all_cut_mechs = {i for e in cut_edges for i in row["group_members"][e]}
    actual_support = {
        i
        for i, (ends, logical) in enumerate(row["columns"])
        if logical ^ (len(set(ends) & mask) % 2)
    }
    paid_mechs = {i for e in paid_edges for i in row["group_members"][e]}
    assert all_cut_mechs == actual_support and all(
        i in paid_mechs or set(row["columns"][i][0]) & paid_nodes for i in actual_support
    )
    ticks = [node_ticks[v] for v in paid_nodes] + [edge_ticks[e] for e in paid_edges]
    lower_product = F(prod(ticks), GRID ** len(ticks))
    model_bound = odds_factor * (1 - lower_product)
    return {
        "lambda": str(coupling),
        "detector_mask": sorted(mask),
        "paid_nodes": sorted(paid_nodes),
        "paid_group_edges": sorted(paid_edges),
        "logical_residual_mechanisms": len(actual_support),
        "parity_decoder_upper_percent": ceiling_text(100 * model_bound, 8),
        "optimal_upper_clipped_percent": ceiling_text(100 * min(F(1, 2), model_bound), 8),
    }


def run(inputs):
    configs = verify_inputs(inputs, DEVICE / "willow_source_manifest.json")
    records = []
    test_count = 0
    for row in config_rows(inputs, configs):
        pairs = [v for v, _ in row["signatures"] if len(v) == 2]
        queries = [(v,) for v in sorted(row["retained"])] + pairs
        assert len(set(queries)) == len(queries)
        test_count += len(queries)
        # Computational path reads detectors and dictionary geometry only.
        bits = binary_parity_inputs(row["source"], 50000, len(row["coordinates"]))[25000:]
        values = count_parities(bits, queries)
        counts = dict(zip(queries, map(int, values)))
        alpha = alpha_per_tail(13026)
        upper = kl_enclosure(values, len(bits), alpha, upper=True)
        lower = kl_enclosure(values, len(bits), alpha, upper=False)
        records.append(
            {
                "config": row["path"],
                "cases": [
                    certificate(row, counts, upper, lower, j)
                    for j in (Decimal("0"), Decimal("0.1"))
                ],
            }
        )
    assert test_count == 13026
    return {"covered_parity_family": test_count, "confidence": "0.95", "records": records}
