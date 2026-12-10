"""Score three fixed decoders and bound the mean error across independent shots."""

from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pymatching
from scipy.optimize import brentq
from scipy.special import rel_entr

DEVICE = Path(__file__).resolve().parent
from run_willow import (
    BLOCK_SIZE,
    HELDOUT_START,
    binary_parity_inputs,
    config_rows,
    nominal_greedy_decoder,
    read_observables,
)
from willow_observations import verified_member
from willow_intervals import kl_endpoint
from willow_paths import verify_inputs

DECODERS = ("projected_greedy", "projected_matching", "archived_harmony")


def projected_matching(row, rates, retained):
    graph = pymatching.Matching()
    index = {v: i for i, v in enumerate(retained)}
    for (vertices, logical), p in zip(row["signatures"], rates):
        weight = math.log1p(-p) - math.log(p)
        attributes = {"weight": weight, "fault_ids": {0} if logical else set()}
        if len(vertices) == 1:
            graph.add_boundary_edge(index[vertices[0]], **attributes)
        elif len(vertices) == 2:
            graph.add_edge(index[vertices[0]], index[vertices[1]], **attributes)
        else:
            raise ValueError(
                "The validated projected dictionaries have one or two endpoints per edge"
            )
    if (graph.num_detectors, graph.num_edges, graph.num_fault_ids) != (
        len(retained),
        len(rates),
        1,
    ):
        raise ValueError("The graph dropped an endpoint, parallel edge or observable")
    return graph


def limits(count, shots, alpha):
    upper = kl_endpoint(count, shots, alpha, upper=True)
    # Independent numeric inversion using SciPy, then check the outward grid endpoint.
    p = count / shots

    def eq(q):
        return shots * (rel_entr(p, q) + rel_entr(1 - p, 1 - q)) + math.log(float(alpha))

    root = 1.0 if count == shots else brentq(eq, p, 1.0, xtol=2e-15)
    if not -3e-15 <= float(upper) - root <= 1.01e-12:
        raise ValueError("Independent inversion differs from the certified endpoint")
    return {
        "shots": shots,
        "misses": count,
        "observed_percent": str(100 * D(count) / shots),
        "upper_fraction": str(upper),
        "upper_percent_rounded_up": str((100 * upper).quantize(D(".01"), rounding=ROUND_CEILING)),
    }


def prep_names(archive, manifest, config):
    name = config + "/sweep_bits.b8"
    data = verified_member(archive, manifest, name)
    settings = np.frombuffer(data, np.uint8).reshape(50000, -1)[HELDOUT_START:]
    tags = []
    for group in settings.reshape(-1, BLOCK_SIZE, settings.shape[1]):
        if not np.all(group == group[0]):
            raise ValueError("Preparation changes within a source block")
        tags.append(group[0].tobytes().hex())
    if len(set(tags)) != 5:
        raise ValueError("Expected five distinct preparations in each evaluated file")
    return tags


def run(inputs):
    configs = verify_inputs(inputs, DEVICE / "willow_source_manifest.json")
    previous = {
        r["config"]: r
        for r in json.loads((DEVICE / "results/willow_comparison.json").read_text())["records"]
    }
    manifest = json.loads((DEVICE / "willow_d56_manifest.json").read_text())["members"]
    family = len(configs) * len(DECODERS) * (1 + 5)
    if family != 108:
        raise ValueError("Expected 6 files, 3 fixed rules, one pool and five blocks")
    with localcontext() as ctx:
        ctx.prec = 55
        ctx.rounding = ROUND_FLOOR
        alpha = D(".05") / family
    rows = []
    with ZipFile(DEVICE / "willow_d56_subset.zip") as archive:
        for row in config_rows(inputs, configs):
            name = row["path"]
            greedy, rates = nominal_greedy_decoder(
                row["graph"], row["group_members"], row["probabilities"], row["retained"]
            )
            matching = projected_matching(row, rates, greedy.retained)
            syndromes = binary_parity_inputs(row["source"], 50000, len(row["coordinates"]))[
                HELDOUT_START:
            ]
            projected = np.ascontiguousarray(syndromes[:, greedy.retained])
            fixed_g = greedy.predict(projected)
            fixed_m = matching.decode_batch(projected)[:, 0]
            packed = np.packbits(projected, axis=1, bitorder="little")
            replay = matching.decode_batch(
                packed, bit_packed_shots=True, bit_packed_predictions=True
            )
            if replay.shape != (len(projected), 1) or not np.array_equal(replay[:, 0], fixed_m):
                raise ValueError("Packed and unpacked decoder predictions disagree")
            # The two projected rules have used no logical labels.
            actual, harmony = read_observables(row)
            truth = actual[HELDOUT_START:]
            tags = prep_names(archive, manifest, name)
            result = {
                "config": name,
                "distance": row["metadata"]["distance"],
                "basis": row["metadata"]["basis"],
                "detectors_recorded": len(row["coordinates"]),
                "detectors_projected": len(greedy.retained),
                "first_archive_row_one_based": HELDOUT_START + 1,
                "by_decoder": {},
            }
            for rule, prediction in zip(DECODERS, (fixed_g, fixed_m, harmony[HELDOUT_START:])):
                misses = truth != prediction
                blocks = [
                    limits(int(g.sum()), len(g), alpha) for g in misses.reshape(5, BLOCK_SIZE)
                ]
                for i, b in enumerate(blocks):
                    b.update(
                        archive_block=i + 1 + HELDOUT_START // BLOCK_SIZE,
                        sweep_hex_little_endian=tags[i],
                    )
                pooled = limits(int(misses.sum()), len(truth), alpha)
                result["by_decoder"][rule] = {
                    "pooled": pooled,
                    "blocks": blocks,
                    "max_block_upper_percent_rounded_up": str(
                        max(D(b["upper_percent_rounded_up"]) for b in blocks)
                    ),
                }
            for published, rule in [
                ("hardware_greedy_misses", "projected_greedy"),
                ("hardware_harmony_misses", "archived_harmony"),
            ]:
                if previous[name][published] != result["by_decoder"][rule]["pooled"]["misses"]:
                    raise ValueError("Raw count differs from the audited manuscript")
            rows.append(result)
    return {
        "method": "one-sided inverted Bernoulli KL tail for the mean of independent, possibly heterogeneous error indicators",
        "simultaneous_family": family,
        "family_noncoverage": "0.05",
        "noncoverage_per_endpoint": str(alpha),
        "matching_version": pymatching.__version__,
        "records": rows,
    }
