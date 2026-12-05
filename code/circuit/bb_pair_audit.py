"""Two-probe certificate for repeated BB extraction. Only the CLI needs SciPy."""

import argparse
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, MAX_EMAX, MIN_EMIN, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
import json
from math import inf, nextafter
from pathlib import Path


@dataclass(frozen=True)
class BBCode:
    ell: int
    m: int
    a: tuple[int, int, int]
    b: tuple[int, int, int]
    data_distance: int
    noisy_cycles: int
    reported_circuit_distance: int

    @property
    def half(self):
        return self.ell * self.m


GROSS = BBCode(12, 6, (3, 1, 2), (3, 1, 2), 12, 12, 10)
TWO_GROSS = BBCode(12, 12, (3, 2, 7), (3, 1, 2), 18, 18, 16)
X_ORDER = (-1, 1, 4, 3, 5, 0, 2)
Z_ORDER = (3, 5, 0, 1, 2, 4, -1)
RATE_NUMERATOR = {"cnot": 12, "idle": 10, "reset": 15, "measure": 15}


def support(word):
    while word:
        bit = word & -word
        yield bit.bit_length() - 1
        word ^= bit


def xor_words(words):
    result = 0
    for word in words:
        result ^= word
    return result


def shift(code, q, offset):
    x, y = divmod(q, code.m)
    dx, dy = offset
    return ((x + dx) % code.ell) * code.m + (y + dy) % code.m


def neighbors(code, check, sector):
    a = ((code.a[0], 0), (0, code.a[1]), (0, code.a[2]))
    b = ((0, code.b[0]), (code.b[1], 0), (code.b[2], 0))
    if sector == "X":
        return tuple(shift(code, check, d) for d in a) + tuple(
            code.half + shift(code, check, d) for d in b
        )
    return tuple(shift(code, check, (-dx, -dy)) for dx, dy in b) + tuple(
        code.half + shift(code, check, (-dx, -dy)) for dx, dy in a
    )


def check_rows(code, sector):
    return tuple(
        xor_words(1 << j for j in neighbors(code, a, sector))
        for a in range(code.half)
    )


def gf2_basis(rows):
    basis = {}
    for row in rows:
        row = gf2_reduce(row, basis)
        if row:
            basis[row.bit_length() - 1] = row
    return basis


def gf2_reduce(row, basis):
    for bit in sorted(basis, reverse=True):
        if (row >> bit) & 1:
            row ^= basis[bit]
    return row


@dataclass(frozen=True)
class Operation:
    kind: str
    q: tuple[int, ...]
    sector: str = ""
    index: int = -1
    noisy: bool = False


def circuit(code, noisy_cycles):
    """Standard interleaved schedule, with two ideal closing cycles."""
    half = code.half
    result = []
    for cycle in range(noisy_cycles + 2):
        noisy = cycle < noisy_cycles
        for layer, (x_step, z_step) in enumerate(zip(X_ORDER, Z_ORDER)):
            if layer == 0:
                result.extend(
                    Operation("reset", (2 * half + i,), "X", i, noisy)
                    for i in range(half)
                )
            if layer == 6:
                result.extend(
                    Operation("measure", (3 * half + i,), "Z", cycle * half + i, noisy)
                    for i in range(half)
                )
            used_data = set()
            for sector, step in (("X", x_step), ("Z", z_step)):
                if step < 0:
                    continue
                for check in range(half):
                    datum = neighbors(code, check, sector)[step]
                    assert datum not in used_data
                    used_data.add(datum)
                    q = (2 * half + check, datum) if sector == "X" else (datum, 3 * half + check)
                    result.append(Operation("cnot", q, sector, check, noisy))
            result.extend(
                Operation("idle", (q,), index=q, noisy=noisy)
                for q in range(2 * half) if q not in used_data
            )
        result.extend(Operation("idle", (q,), index=q, noisy=noisy) for q in range(2 * half))
        result.extend(
            Operation("measure", (2 * half + i,), "X", cycle * half + i, noisy)
            for i in range(half)
        )
        # The first Z ancillas are already prepared ideally. Each noisy cycle
        # ends with a noisy Z reset, including the reset before the closing cycles.
        result.extend(
            Operation("reset", (3 * half + i,), "Z", i, noisy)
            for i in range(half)
        )
    return result


def verify_ideal_schedule(code):
    """Interleaving equals serial ideal X-check then Z-check extraction."""
    half = code.half
    ops = [op for op in circuit(code, 1) if op.kind == "cnot"][:12 * half]

    def linear_cnot_action(ordered):
        classical_parities = [1 << q for q in range(4 * half)]
        for op in ordered:
            control, target = op.q
            classical_parities[target] ^= classical_parities[control]
        return classical_parities

    interleaved = linear_cnot_action(ops)
    serial = linear_cnot_action(sorted(ops, key=lambda op: op.sector))
    assert interleaved == serial
    for sector in ("X", "Z"):
        for check, row in enumerate(check_rows(code, sector)):
            actual = xor_words(1 << q for op in ops if op.sector == sector and op.index == check for q in op.q if q < 2 * half)
            assert actual == row
    return True


@dataclass(frozen=True)
class Slot:
    kind: str
    orbit: int
    operation_index: int
    # Detector union for the X/Z projected alphabet, and all fault outcomes.
    detectors: int
    outcome_detectors: tuple[int, ...]
    data: tuple[int, ...]


def propagated_slots(code, noisy_cycles, sector):
    """Reverse-propagate each binary unit fault to detections and terminal data."""
    half = code.half
    n = 2 * half
    d_count = (noisy_cycles + 2) * half
    opposite = {"X": "Z", "Z": "X"}[sector]
    data_mask = (1 << n) - 1
    wire = [1 << q for q in range(n)] + [0] * n
    raw_slots = []
    for operation_index, op in reversed(list(enumerate(circuit(code, noisy_cycles)))):
        q = op.q[0]
        if op.kind == "measure" and op.sector == opposite:
            wire[q] ^= 1 << (n + op.index)
            if op.index + half < d_count:
                wire[q] ^= 1 << (n + op.index + half)
        if op.noisy and (op.kind in ("idle", "cnot") or op.sector == opposite):
            signatures = tuple(wire[q] for q in op.q)
            outcomes = signatures if len(signatures) == 1 else (*signatures, signatures[0] ^ signatures[1])
            d = 0
            for outcome in outcomes:
                d |= outcome >> n
            # In each block of translates, site 0 is an orbit representative.
            raw_slots.append(Slot(
                op.kind, op.index % half, operation_index, d, tuple(x >> n for x in outcomes),
                tuple(x & data_mask for x in outcomes),
            ))
        if op.kind == "reset":
            wire[q] = 0
        elif op.kind == "cnot":
            source, destination = op.q if sector == "X" else op.q[::-1]
            wire[source] ^= wire[destination]
    return tuple(reversed(raw_slots))


def verify_propagation(code, slots, sector):
    """Verify a small terminal representative for each original fault outcome."""
    same = check_rows(code, sector)
    opposite = check_rows(code, {"X": "Z", "Z": "X"}[sector])
    data_words = set(word for slot in slots for word in slot.data)
    hook = hook_weights(slots, same)
    assert max(hook.values()) == 3
    x_basis = gf2_basis(same)
    z_basis = gf2_basis(opposite)
    assert all((a & b).bit_count() % 2 == 0 for a in same for b in opposite)
    for slot in slots:
        for detectors, word in zip(slot.outcome_detectors, slot.data):
            terminal_syndrome = 0
            for check in support(detectors):
                terminal_syndrome ^= 1 << (check % code.half)
            assert terminal_syndrome == sum(1 << j for j, check in enumerate(opposite) if (check & word).bit_count() % 2)
            if not detectors:
                assert gf2_reduce(word, x_basis) == 0
    return {
        "logical_qubits": 2 * code.half - len(x_basis) - len(z_basis),
        "terminal_hook_bound": 3,
        "unique_terminal_words_including_zero": len(data_words),
        "verified_distance_lower_bound": (code.data_distance + 2) // 3,
    }


def hook_weights(slots, check_masks):
    """Weights of certified representatives, with at most one stabilizer applied."""
    return {
        word: min(word.bit_count(), *((word ^ check).bit_count() for check in check_masks))
        for word in set(word for slot in slots for word in slot.data)
    }


def hook_character_weights(outcome_weights):
    """Nonnegative coefficients solving h(a)=sum_{u dot a=1} weight[u]."""
    if len(outcome_weights) == 1:
        return (Fraction(outcome_weights[0]),)
    a, b, both = outcome_weights
    result = (Fraction(a + both - b, 2), Fraction(b + both - a, 2), Fraction(a + b - both, 2))
    if min(result) < 0:
        raise ValueError("Hook weights are not representable by randomized binary characters")
    return result


def hook_pair_design(code, slots, sector):
    h = hook_weights(slots, check_rows(code, sector))
    amplitudes = []
    means_over_p = []
    for slot in slots:
        weights = tuple(h[word] for word in slot.data)
        amplitudes.append(sum(hook_character_weights(weights)))
        means_over_p.append(Fraction(RATE_NUMERATOR[slot.kind] * sum(weights), 15 * len(weights)))
    return {
        "positive_weight_slots": sum(a > 0 for a in amplitudes),
        "total_pair_sampling_weight": str(pair_products(amplitudes)),
        "iid_weight_product_coefficient": str(pair_products(means_over_p)),
    }


def prefix_sums(weights):
    result = [0]
    for weight in weights:
        result.append(result[-1] + weight)
    return result


class HookPairSampler:
    """Sample a distinct pair of operation indices and one parity mask each."""

    def __init__(self, code, slots, sector):
        h = hook_weights(slots, check_rows(code, sector))
        self.operation_indices = []
        self.mask_prefix = []
        for slot in slots:
            weights = hook_character_weights(tuple(h[word] for word in slot.data))
            doubled = tuple(int(w * 2) for w in weights)
            if sum(doubled):
                self.operation_indices.append(slot.operation_index)
                self.mask_prefix.append(prefix_sums(doubled))
        site_weights = [prefix[-1] for prefix in self.mask_prefix]
        self.site_prefix = prefix_sums(site_weights)
        if len(site_weights) < 2:
            raise ValueError("The pair design needs at least two positive-weight slots")
        total = self.site_prefix[-1]
        self.first_prefix = prefix_sums([w * (total - w) for w in site_weights])

    @staticmethod
    def weighted_index(prefix, rng):
        return bisect_right(prefix, rng.randrange(prefix[-1])) - 1

    def sample(self, rng):
        i = self.weighted_index(self.first_prefix, rng)
        before_i, after_i = self.site_prefix[i:i + 2]
        ticket = rng.randrange(self.site_prefix[-1] - (after_i - before_i))
        if ticket >= before_i:
            ticket += after_i - before_i
        j = bisect_right(self.site_prefix, ticket) - 1
        return tuple(sorted(
            (self.operation_indices[k], self.weighted_index(self.mask_prefix[k], rng) + 1)
            for k in (i, j)
        ))


class PooledHookSampler:
    """Sample the sector and its pair for one block-infidelity audit shot."""

    def __init__(self, code, noisy_cycles):
        self.sectors = ("X", "Z")
        self.samplers = tuple(
            HookPairSampler(code, propagated_slots(code, noisy_cycles, sector), sector)
            for sector in self.sectors
        )
        # Both sectors use the same lower bound on the data distance, hence
        # the same failure witness; their weights are proportional to M.
        self.sector_prefix = prefix_sums([sampler.first_prefix[-1] for sampler in self.samplers])

    def sample(self, rng):
        i = HookPairSampler.weighted_index(self.sector_prefix, rng)
        return self.sectors[i], self.samplers[i].sample(rng)


def pair_products(items):
    return (sum(items) ** 2 - sum(x * x for x in items)) / 2


def hook_witness(data_distance):
    threshold = (data_distance + 1) // 2
    triples, rest = divmod(threshold, 3)
    return 9 * triples * (triples - 1) // 2 + 3 * triples * rest


def pair_counts(slots, half, powers):
    """Count edges and reference-weight numerators using exact spatial translations."""
    visible = tuple(slot for slot in slots if slot.detectors)
    of_detector = {}
    for j, slot in enumerate(visible):
        for detector in support(slot.detectors):
            of_detector.setdefault(detector, set()).add(j)
    adjacency = []
    for j, slot in enumerate(visible):
        neighbors = set().union(*(of_detector[q] for q in support(slot.detectors)))
        neighbors.remove(j)
        adjacency.append(neighbors)
    degrees = {power: Counter() for power in powers}
    for j, slot in enumerate(visible):
        if slot.orbit:
            continue
        seen = {j}
        layer = {j}
        for power in range(1, max(powers) + 1):
            layer = set().union(*(adjacency[k] for k in layer)) - seen
            seen |= layer
            if power in degrees:
                degrees[power].update((slot.kind, visible[k].kind) for k in seen - {j})
    output = {}
    for power, coefficients in degrees.items():
        directed = sum(coefficients.values()) * half
        weighted = sum(count * RATE_NUMERATOR[a] * RATE_NUMERATOR[b] for (a, b), count in coefficients.items()) * half
        assert directed % 2 == weighted % 2 == 0
        output[str(power)] = {"pairs": directed // 2, "iid_rate_coefficient": str(Fraction(weighted // 2, 225))}
    return output


def complete_pair_counts(slots):
    rates = [RATE_NUMERATOR[slot.kind] for slot in slots if slot.detectors]
    total = len(rates)
    weighted = sum(rates) ** 2 - sum(x * x for x in rates)
    return {"pairs": total * (total - 1) // 2, "iid_rate_coefficient": str(Fraction(weighted // 2, 225))}


def pair_witness(distance_lower_bound, power):
    r = (distance_lower_bound + 1) // 2
    if r < 2:
        raise ValueError("A pair witness requires a decoder radius of at least one")
    if power == "all":
        return r * (r - 1) // 2
    if power == "3":
        return 1
    radius = int(power) // 2
    if radius < 2:
        raise ValueError("Graph radius does not imply a nonzero witness count")
    return r - max(1, r // radius)


def cp_upper(successes, trials, alpha):
    """One-sided Clopper–Pearson inversion without Gaussian approximation."""
    from math import expm1, log

    from scipy.special import betaincinv

    if trials <= 0 or not 0 <= successes <= trials or not 0 < alpha < 1:
        raise ValueError("Invalid binomial confidence-bound arguments")
    if successes == trials:
        return 1.0
    estimate = -expm1(log(alpha) / trials) if successes == 0 else float(betaincinv(successes + 1, trials - successes, 1 - alpha))
    candidate = nextafter(estimate, inf)
    target = Decimal(str(alpha))
    increment = max(candidate * 1e-9, nextafter(candidate, inf) - candidate)
    while candidate < 1 and binomial_cdf_bound(successes, trials, candidate, upper=True) > target:
        candidate += increment
        increment *= 2
    return min(1.0, candidate)


def decimal_power(base, exponent):
    result = Decimal(1)
    while exponent:
        if exponent & 1:
            result *= base
        exponent >>= 1
        if exponent:
            base *= base
    return result


def binomial_cdf_bound(successes, trials, probability, *, upper):
    """Enclose a binomial CDF with directed decimal arithmetic."""
    p = Decimal.from_float(probability)
    one = Decimal(1)
    if successes == trials or probability == 0:
        return one
    if probability == 1:
        return Decimal(0)
    rounding = ROUND_CEILING if upper else ROUND_FLOOR
    opposite = ROUND_FLOOR if upper else ROUND_CEILING
    with localcontext() as context:
        context.prec = 40
        context.Emin = MIN_EMIN
        context.Emax = MAX_EMAX
        context.rounding = opposite
        ratio_denominator = one - p
        context.rounding = rounding
        term = decimal_power(one - p, trials)
        ratio = p / ratio_denominator
        total = term
        for j in range(1, successes + 1):
            term *= ratio * (trials - j + 1) / j
            total += term
        return total


def design_count(trials, theta_exact, alpha):
    from scipy.stats import binom

    theta = upper_float(theta_exact)
    c = int(binom.ppf(1 - alpha, trials, theta))
    while binomial_cdf_bound(c, trials, theta, upper=False) < 1 - Decimal(str(alpha)):
        c += 1
    return c


def upper_float(exact):
    value = float(exact)
    return nextafter(value, inf) if Fraction.from_float(value) < exact else value


def numerical_row(summary, distance, power, p, shots, alpha=0.05):
    """Simultaneous block upper bound and at least 95% design-assurance quantiles."""
    pass_probabilities = []
    caps = []
    population_caps = []
    quantiles = []
    k = pair_witness(distance, power)
    for sector in ("X", "Z"):
        design = summary[sector]["pair_designs"][power]
        edge_total = design["pairs"]
        iid_score_exact = Fraction(design["iid_rate_coefficient"]) * Fraction(str(p)) ** 2
        theta_exact = Fraction(4, 9) * iid_score_exact / edge_total
        iid_pair_expectation = float(iid_score_exact)
        theta = float(theta_exact)
        count = design_count(shots, theta_exact, alpha / 2)
        caps.append(cp_upper(count, shots, alpha / 2) * edge_total / ((4 / 9) * k))
        population_caps.append(iid_pair_expectation / k)
        quantiles.append(count)
        pass_probabilities.append(theta)
    return {
        "distance_lower_bound": distance,
        "pair_design": power,
        "witness_pairs": k,
        "p": p,
        "shots_per_sector": shots,
        "iid_joint_mismatch_rate_X_Z": pass_probabilities,
        "design_count_X_Z": quantiles,
        "uncapped_population_bound": sum(population_caps),
        "population_bound": min(1, sum(population_caps)),
        "uncapped_finite_shot_bound_at_design_counts": sum(caps),
        "finite_shot_bound_at_design_counts": min(1, sum(caps)),
    }


def hook_numerical_row(summary, data_distance, p, shots, alpha=0.05):
    k = hook_witness(data_distance)
    thetas = []
    counts = []
    population_caps = []
    finite_caps = []
    for sector in ("X", "Z"):
        design = summary[sector]["hook_pair_design"]
        exact_sampling_weight = Fraction(design["total_pair_sampling_weight"])
        exact_population_score = Fraction(design["iid_weight_product_coefficient"]) * Fraction(str(p)) ** 2
        theta_exact = exact_population_score / exact_sampling_weight
        sampling_weight = float(exact_sampling_weight)
        population_score = float(exact_population_score)
        theta = float(theta_exact)
        count = design_count(shots, theta_exact, alpha / 2)
        thetas.append(theta)
        counts.append(count)
        population_caps.append(population_score / k)
        finite_caps.append(sampling_weight * cp_upper(count, shots, alpha / 2) / k)
    return {
        "p": p,
        "shots_per_sector": shots,
        "witness_weight": k,
        "iid_joint_mismatch_rate_X_Z": thetas,
        "design_count_X_Z": counts,
        "uncapped_population_bound": sum(population_caps),
        "population_bound": min(1, sum(population_caps)),
        "uncapped_finite_shot_bound_at_design_counts": sum(finite_caps),
        "finite_shot_bound_at_design_counts": min(1, sum(finite_caps)),
    }


def pooled_hook_numerical_row(summary, data_distance, p, shots, alpha=0.05):
    k = hook_witness(data_distance)
    designs = [summary[sector]["hook_pair_design"] for sector in ("X", "Z")]
    sampling_mass = sum(Fraction(design["total_pair_sampling_weight"]) for design in designs)
    iid_score = sum(Fraction(design["iid_weight_product_coefficient"]) for design in designs) * Fraction(str(p)) ** 2
    theta = iid_score / sampling_mass
    count = design_count(shots, theta, alpha)
    cap = upper_float(sampling_mass * Fraction.from_float(cp_upper(count, shots, alpha)) / k)
    return {
        "p": p,
        "shots_total": shots,
        "witness_weight": k,
        "iid_joint_mismatch_rate": float(theta),
        "design_count": count,
        "uncapped_population_bound": upper_float(iid_score / k),
        "uncapped_finite_shot_bound_at_design_count": cap,
        "finite_shot_bound_at_design_count": min(1, cap),
    }


def generate():
    results = {}
    for code in (GROSS, TWO_GROSS):
        verify_ideal_schedule(code)
        for cycles in (2, code.noisy_cycles):
            summary = {}
            for sector in ("X", "Z"):
                slots = propagated_slots(code, cycles, sector)
                design = pair_counts(slots, code.half, (3, 4))
                design["all"] = complete_pair_counts(slots)
                summary[sector] = {
                    "categorical_sector_slots": len(slots),
                    "detector_visible_slots": sum(bool(slot.detectors) for slot in slots),
                    "slot_counts": dict(Counter(slot.kind for slot in slots)),
                    "pair_designs": design,
                    "hook_pair_design": hook_pair_design(code, slots, sector),
                    **verify_propagation(code, slots, sector),
                }
            # Keep external distance inputs explicitly conditional on applicability.
            rows = []
            local_distance = summary["X"]["verified_distance_lower_bound"]
            for lower in (local_distance, code.reported_circuit_distance):
                for power in ("3", "4", "all"):
                    for p in (0.00001, 0.00003, 0.0001, 0.0003, 0.001):
                        for shots in (10**7, 10**8, 10**9, 10**10):
                            rows.append(numerical_row(summary, lower, power, p, shots))
            summary["design_cases"] = rows
            summary["hook_design_cases"] = [
                hook_numerical_row(summary, code.data_distance, p, shots)
                for p in (0.00001, 0.00003, 0.0001, 0.0003, 0.001)
                for shots in (10**7, 10**8, 10**9, 10**10)
            ]
            summary["pooled_hook_design_cases"] = [
                pooled_hook_numerical_row(summary, code.data_distance, p, shots)
                for p in (0.00001, 0.00003, 0.0001, 0.0003, 0.001)
                for shots in (10**7, 10**8, 2 * 10**8, 10**9, 2 * 10**9, 10**10, 2 * 10**10)
            ]
            results[f"{2 * code.half}_data_{cycles}_cycles"] = summary
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("bb_pair_audit_results.json"))
    args = parser.parse_args()
    args.output.write_text(json.dumps(generate(), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
