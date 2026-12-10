"""Independent implementation using the native Stim DEM and alternative matching API."""

from collections import defaultdict
from functools import lru_cache
import math
import numpy as np
import pymatching
import stim
from scipy.optimize import brentq
from scipy.special import rel_entr


@lru_cache(None)
def interval(k, n, alpha, upper):
    p = k / n

    def f(q):
        return n * (rel_entr(p, q) + rel_entr(1 - p, 1 - q)) + math.log(alpha)

    if upper:
        return 1.0 if k == n else brentq(f, p, 1.0, xtol=1e-15)
    return 0.0 if k == 0 else brentq(f, 0.0, p, xtol=1e-15)


def crosscheck(inputs, estimates, detector_results):
    """Rebuild projected matching from Stim, then verify counts and cut covers."""
    cutinfo = {r["config"]: r["cases"] for r in detector_results["records"]}
    counts = []
    for r in estimates["records"]:
        name = r["config"]
        base = inputs / name
        m = stim.DetectorErrorModel(
            (base / "decoding_results/harmony_decoder_with_si1000_prior/error_model.dem")
            .read_bytes()
            .decode()
        )
        coords = m.get_detector_coordinates()
        retained = sorted(
            v
            for v, (x, y, t, *extra) in coords.items()
            if t == 30 or int(x) % 2 == (r["basis"] == "X")
        )
        keep = set(retained)
        dense = {v: i for i, v in enumerate(retained)}
        groups = defaultdict(list)
        original = []
        for event in m.flattened():
            if event.type != "error":
                continue
            v = set()
            bit = 0
            for t in event.targets_copy():
                if t.is_relative_detector_id():
                    v ^= {t.val}
                if t.is_logical_observable_id():
                    bit ^= 1
            original.append((v, bit))
            ends = tuple(sorted(v & keep))
            if ends or bit:
                groups[ends, bit].append(event.args_copy()[0])
        z = stim.DetectorErrorModel()
        for (ends, bit), probs in sorted(groups.items()):
            q = -math.expm1(sum(math.log1p(-2 * p) for p in probs)) / 2
            tags = [stim.target_relative_detector_id(dense[v]) for v in ends]
            if bit:
                tags.append(stim.target_logical_observable_id(0))
            z.append("error", q, tags)
        graph = pymatching.Matching.from_detector_error_model(z)
        raw = np.frombuffer((base / "detection_events.b8").read_bytes(), np.uint8).reshape(
            50000, -1
        )[25000:]
        bits = np.unpackbits(raw, axis=1, bitorder="little")
        compressed = np.packbits(bits[:, retained], axis=1, bitorder="little")
        actual = np.frombuffer((base / "obs_flips_actual.b8").read_bytes(), np.uint8)[25000:]
        pred = graph.decode_batch(compressed, bit_packed_shots=True, bit_packed_predictions=True)[
            :, 0
        ]
        harmony = np.frombuffer(
            (
                base / "decoding_results/harmony_decoder_with_si1000_prior/obs_flips_predicted.b8"
            ).read_bytes(),
            np.uint8,
        )[25000:]
        for rule, predicted in [("projected_matching", pred), ("archived_harmony", harmony)]:
            e = actual != predicted
            assert e.sum() == r["by_decoder"][rule]["pooled"]["misses"], name
            assert e.reshape(5, 5000).sum(axis=1).tolist() == [
                b["misses"] for b in r["by_decoder"][rule]["blocks"]
            ]
        ss = {v: int(bits[:, v].sum()) for v in retained}
        pp = {
            ends: int((bits[:, ends[0]] ^ bits[:, ends[1]]).sum())
            for ends, bit in groups
            if len(ends) == 2
        }
        summaries = []
        for c in cutinfo[name]:
            mask = set(c["detector_mask"])
            paid = set(c["paid_nodes"])
            grp = set(c["paid_group_edges"])
            edges = set(sorted(groups)[i] for i in grp)
            active = 0
            for ends, label in original:
                if label ^ (len(ends & mask) % 2):
                    active += 1
                    assert (ends & paid) or (tuple(sorted(ends & keep)), label) in edges
            assert active == c["logical_residual_mechanisms"]
            a = math.exp(2 * float(c["lambda"]))
            noncoverage = 0.05 / (2 * 13026)
            lower_prod = {
                v: max(0, 1 - (1 + a) * interval(k, 25000, noncoverage, True))
                for v, k in ss.items()
            }
            factors = [lower_prod[v] for v in paid]
            for ends, _ in edges:
                t = max(lower_prod[v] for v in ends)
                if len(ends) == 2:
                    den = 1 - (1 + 1 / a) * interval(pp[ends], 25000, noncoverage, False)
                    if den > 0:
                        t = max(t, math.sqrt(math.prod(lower_prod[v] for v in ends) / den))
                factors.append(min(1, t))
            value = 100 * a / (1 + a) * (1 - math.prod(factors))
            reported = float(c["parity_decoder_upper_percent"])
            assert value - 1e-12 <= reported <= value + 1e-7, (name, value, reported)
            summaries.append(reported)
        counts.append(
            {
                "config": name,
                "native_stim_matching_and_archived_harmony_exact_count_replay": True,
                "all_five_block_counts_match": True,
                "cut_witnesses_verified_from_full_raw_mechanisms": summaries,
            }
        )
    return counts
