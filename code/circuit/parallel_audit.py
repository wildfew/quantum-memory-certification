"""Same-basis port readout and prospective planning for the BB circuits."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
import csv
from fractions import Fraction
from functools import lru_cache
import json
from math import comb, expm1, log1p
from pathlib import Path
from random import SystemRandom
import sys

import numpy as np

from bb_pair_audit import (
    GROSS, TWO_GROSS, RATE_NUMERATOR, check_rows, circuit, cp_upper,
    design_count, gf2_basis, gf2_reduce, propagated_slots, upper_float,
    verify_ideal_schedule,
)


@dataclass(frozen=True)
class Probe:
    operation_index: int
    kind: str
    wires: tuple
    masks: tuple
    words: tuple


@dataclass(frozen=True)
class SectorDesign:
    sector: str
    threshold: int
    n: int
    total_port_wires: int
    probes: tuple

    @property
    def readouts(self):
        return sum(len(probe.masks) for probe in self.probes)

    def terminal_word(self, observations):
        """Map one decoded parity-offset integer per active port to data."""
        result = 0
        for probe, observed in zip(self.probes, observations, strict=True):
            if not 0 <= observed < len(probe.words):
                raise ValueError(f"Invalid bit string at port {probe.operation_index}")
            result ^= probe.words[observed]
        return result

    def score(self, observations):
        return int(self.terminal_word(observations).bit_count() >= self.threshold)


def representative_choices(slot, class_of, best_representative):
    outcomes = (0, *slot.data)
    classes = tuple(class_of(word) for word in outcomes)
    representatives = {}
    for word, error_class in zip(outcomes, classes):
        candidate = best_representative(word)
        prior = representatives.get(error_class, candidate)
        representatives[error_class] = min((prior, candidate), key=lambda word: (word.bit_count(), word))
    if len(representatives) == 1:
        return (), ()
    if len(representatives) == len(outcomes):
        masks = (1,) if len(outcomes) == 2 else (1, 2)
        return masks, tuple(representatives[error_class] for error_class in classes)
    # Two wires of quotient rank one. The nonzero class is the value of one parity.
    mask = int(classes[1] != 0) + 2 * int(classes[2] != 0)
    assert mask and (classes[3] != 0) == (mask.bit_count() % 2 == 1)
    nonidentity = next(word for error_class, word in representatives.items() if error_class)
    return (mask,), (0, nonidentity)


@lru_cache(maxsize=None)
def sector_design(code, cycles, sector):
    if cycles < 1 or sector not in ('X', 'Z'):
        raise ValueError('Expected positive cycles and sector X or Z')
    ops = circuit(code, cycles)
    stabilizers = check_rows(code, sector)
    basis = gf2_basis(stabilizers)

    @lru_cache(maxsize=None)
    def class_of(word):
        return gf2_reduce(word, basis)

    @lru_cache(maxsize=None)
    def best_representative(word):
        candidates = (word, *(word ^ row for row in stabilizers))
        return min(candidates, key=lambda candidate: (candidate.bit_count(), candidate))

    probes = []
    for slot in propagated_slots(code, cycles, sector):
        masks, words = representative_choices(slot, class_of, best_representative)
        if not masks:
            continue
        op = ops[slot.operation_index]
        for outcome, word in enumerate((0, *slot.data)):
            relative = sum(((mask & outcome).bit_count() % 2) << j for j, mask in enumerate(masks))
            assert class_of(words[relative]) == class_of(word)
        assert max(word.bit_count() for word in words) <= 3
        probes.append(Probe(slot.operation_index, slot.kind, op.q, masks, words))
    return SectorDesign(sector, (code.data_distance + 1) // 2, 2 * code.half,
                        sum(len(op.q) for op in ops if op.noisy), tuple(probes))


def per_outcome_numerator(probe):
    # Each nonzero output of a rank-d projection of the uniform nonidentity
    # two-qubit Pauli law has multiplicity 2**(4-d), per 15 Pauli letters.
    if probe.kind == 'cnot':
        return 1 << (4 - len(probe.masks))
    assert len(probe.masks) == 1
    return RATE_NUMERATOR[probe.kind]


def truncated_product(a, b):
    return [sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(len(a))]


def truncated_power(poly, exponent):
    result = [1] + [0] * (len(poly) - 1)
    while exponent:
        if exponent & 1:
            result = truncated_product(result, poly)
        exponent >>= 1
        if exponent:
            poly = truncated_product(poly, poly)
    return result


def exact_additive_tail(design, p):
    """Exact Pr(sum_i wt(representative_i) >= threshold) under the reference."""
    denominator = 15 * p.denominator
    threshold = design.threshold
    polynomials = Counter()
    for probe in design.probes:
        coefficient = per_outcome_numerator(probe) * p.numerator
        poly = [denominator - coefficient * (len(probe.words) - 1)] + [0] * (threshold - 1)
        for word in probe.words[1:]:
            weight = word.bit_count()
            if weight < threshold:
                poly[weight] += coefficient
        polynomials[tuple(poly)] += 1

    admissible = [1] + [0] * (threshold - 1)
    for poly, multiplicity in polynomials.items():
        admissible = truncated_product(admissible, truncated_power(poly, multiplicity))
    total = denominator ** len(design.probes)
    return Fraction(total - sum(admissible), total)


def exact_additive_quartic(design, p):
    """Minimize a family of degree-four integer-majorants of the tail event."""
    denominator = 15 * p.denominator
    polynomials = Counter()
    for probe in design.probes:
        coefficient = per_outcome_numerator(probe) * p.numerator
        # The coefficient of z**j in E (1+z)**S is the binomial moment.
        poly = (denominator, *(coefficient * sum(comb(word.bit_count(), j) for word in probe.words[1:])
                               for j in range(1, 5)))
        polynomials[poly] += 1
    moments = [1, 0, 0, 0, 0]
    for poly, multiplicity in polynomials.items():
        moments = truncated_product(moments, truncated_power(poly, multiplicity))

    threshold = design.threshold
    candidates = []
    for a in range(threshold - 3):
        for b in range(a + 2, threshold - 1):
            values = [(s - a) * (s - a - 1) * (s - b) * (s - b - 1) for s in range(5)]
            objective = 0
            for moment in moments:
                objective += values[0] * moment
                values = [y - x for x, y in zip(values, values[1:])]
            scale = (threshold - a) * (threshold - a - 1) * (threshold - b) * (threshold - b - 1)
            candidates.append((Fraction(objective, scale), a, b))
    best, a, b = min(candidates)
    return best / denominator ** len(design.probes), (a, a + 1, b, b + 1)


def xor_weight_mean(design, p):
    """Evaluate the exact parity-product formula for the expectation."""
    log_parities = [0.] * design.n
    for probe in design.probes:
        site_multiplicity = Counter()
        for word in probe.words[1:]:
            while word:
                bit = word & -word
                site_multiplicity[bit.bit_length() - 1] += 1
                word ^= bit
        for site, count in site_multiplicity.items():
            log_parities[site] += log1p(-2 * count * per_outcome_numerator(probe) * float(p) / 15)
    return sum(-expm1(site) / 2 for site in log_parities)


def geometric_indices(rng, limit, rate):
    """Flat positions of successes in independent Bernoulli trials."""
    position = -1
    while position < limit:
        remaining = limit - position
        expected = remaining * rate
        batch = max(32, round(expected + 6 * np.sqrt(expected)))
        indices = np.cumsum(rng.geometric(rate, batch)) + position
        last = np.searchsorted(indices, limit)
        yield indices[:last]
        position = indices[-1]


def xor_weight_histogram(design, p, trials, rng, batch_size=10000):
    """Sample independent categorical ports with sparse Bernoulli draws."""
    if p <= 0:
        return [trials] + [0] * design.n
    words_per_sample = (design.n + 63) // 64
    mask64 = (1 << 64) - 1
    groups = {}
    for probe in design.probes:
        key = (per_outcome_numerator(probe), len(probe.words) - 1)
        groups.setdefault(key, []).append(probe.words[1:])

    compiled = {}
    for key, group in groups.items():
        compiled[key] = np.asarray([[[word >> (64 * i) & mask64 for i in range(words_per_sample)]
                                      for word in port] for port in group], dtype=np.uint64)

    popcount = np.asarray([i.bit_count() for i in range(256)], dtype=np.int16)
    histogram = np.zeros(design.n + 1, dtype=np.int64)
    for start in range(0, trials, batch_size):
        batch = min(batch_size, trials - start)
        terminal = np.zeros((batch, words_per_sample), dtype=np.uint64)
        for (numerator, alternatives), words in compiled.items():
            ports = len(words)
            rate = float(p) * numerator * alternatives / 15
            for indices in geometric_indices(rng, batch * ports, rate):
                shot, port = np.divmod(indices, ports)
                outcome = rng.integers(alternatives, size=len(indices))
                np.bitwise_xor.at(terminal, shot, words[port, outcome])
        weights = popcount[terminal.view(np.uint8)].sum(axis=1)
        histogram += np.bincount(weights, minlength=design.n + 1)
    return histogram.tolist()


def reference_case(code, cycles, p, simulations, shots, alpha, reference_alpha, rng):
    designs = [sector_design(code, cycles, sector) for sector in 'XZ']
    exact_tails = [exact_additive_tail(design, p) for design in designs]
    quartics = [exact_additive_quartic(design, p) for design in designs]
    exact_additive_pooled = sum(exact_tails) / 2
    upper_p = exact_additive_pooled
    output = {
        'data_qubits': designs[0].n,
        'noisy_cycles': cycles,
        'p': str(p),
        'threshold': designs[0].threshold,
        'port_wires_per_execution': designs[0].total_port_wires,
        'readouts_X_Z': [design.readouts for design in designs],
        'two_wire_parities_X_Z': [sum(mask == 3 for probe in design.probes for mask in probe.masks)
                                 for design in designs],
        'exact_additive_tails_X_Z_rounded_up': [upper_float(tail) for tail in exact_tails],
        'best_additive_quartic_block_population_cap': upper_float(min(1, sum(quartic[0] for quartic in quartics))),
        'best_additive_quartic_roots_X_Z': [quartic[1] for quartic in quartics],
        'xor_weight_mean_X_Z': [xor_weight_mean(design, p) for design in designs],
        'shots': shots,
    }
    if simulations:
        histograms = [xor_weight_histogram(design, p, simulations, rng) for design in designs]
        failures = [sum(histogram[design.threshold:]) for histogram, design in zip(histograms, designs)]
        simulated_upper = [cp_upper(failure, simulations, reference_alpha / 2) for failure in failures]
        upper_p = min(upper_p, sum(Fraction.from_float(bound) for bound in simulated_upper) / 2)
        output.update(simulations_per_sector=simulations, simulation_histograms_X_Z=histograms,
                      simulated_counts_X_Z=failures, simulation_upper_X_Z=simulated_upper,
                      simulation_joint_confidence=1 - reference_alpha)

    for label, planned_theta in [('exact_additive', exact_additive_pooled), ('best', upper_p)]:
        count = design_count(shots, planned_theta, alpha)
        bound = min(1., 2 * cp_upper(count, shots, alpha))
        output[f'{label}_pooled_theta_upper'] = upper_float(planned_theta)
        output[f'{label}_planning_count_quantile'] = count
        output[f'{label}_planning_block_cap'] = bound
    return output


def plan(designs, shots, rng, stream):
    output = csv.writer(stream, lineterminator='\n')
    output.writerow(('shot', 'sector', 'operation', 'kind', 'wires', 'basis', 'masks', 'input_minus'))
    for shot in range(shots):
        design = rng.choice(designs)
        basis = {'X': 'Z', 'Z': 'X'}[design.sector]
        for probe in design.probes:
            output.writerow((shot, design.sector, probe.operation_index, probe.kind,
                             ' '.join(map(str, probe.wires)), basis, ' '.join(map(str, probe.masks)),
                             rng.randrange(1 << len(probe.wires))))


def score(designs, shots, alpha, stream):
    """Score plan rows with an added observed relative-parity integer column."""
    sensors = {design.sector: design for design in designs}
    records = iter(csv.DictReader(stream))
    events = 0
    for shot in range(shots):
        first = next(records, None)
        if first is None or first['sector'] not in sensors:
            raise ValueError(f'Missing shot {shot} or unrecognized sector')
        design = sensors[first['sector']]

        def bits():
            for i, probe in enumerate(design.probes):
                row = first if i == 0 else next(records, None)
                if (row is None or int(row['shot']) != shot or row['sector'] != design.sector or
                        int(row['operation']) != probe.operation_index):
                    raise ValueError(f'Shot {shot} requires port {probe.operation_index} in order')
                basis = 'Z' if design.sector == 'X' else 'X'
                if (row['basis'] != basis or row['kind'] != probe.kind or
                        tuple(map(int,row['wires'].split())) != probe.wires or
                        tuple(map(int,row['masks'].split())) != probe.masks or
                        not 0 <= int(row['input_minus']) < 1 << len(probe.wires)):
                    raise ValueError(f"Wrong settings for shot {shot}, operation {probe.operation_index}")
                yield int(row['observed'])

        events += design.score(bits())
    if next(records, None) is not None:
        raise ValueError('Unexpected extra rows in the observations')
    return {'shots': shots, 'events': events, 'confidence': 1 - alpha,
            'block_infidelity_upper': min(1., 2 * cp_upper(events, shots, alpha))}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('reference', 'plan', 'score'))
    parser.add_argument('--qubits', type=int, choices=(144, 288), nargs='+', default=[144, 288])
    parser.add_argument('--cycles', type=int, nargs='+')
    parser.add_argument('--rates', type=Fraction, nargs='+', default=[Fraction('0.001')])
    parser.add_argument('--shots', type=int, default=100000)
    parser.add_argument('--simulations', type=int, default=0)
    parser.add_argument('--seed', type=int, default=2478623)
    parser.add_argument('--alpha', type=float, default=0.05)
    parser.add_argument('--reference-alpha', type=float, default=0.001)
    parser.add_argument('--input', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.shots <= 0 or args.simulations < 0 or not 0 < args.alpha < .5 or not 0 < args.reference_alpha < .5:
        parser.error('Positive shots, nonnegative simulations, and 0 < alpha < .5 required')
    if args.cycles and min(args.cycles) < 1:
        parser.error('Cycles must be positive')
    if any(not 0 < p < Fraction(1, 2) for p in args.rates):
        parser.error('Reference rates must be between zero and 1/2')
    codes = [{144: GROSS, 288: TWO_GROSS}[n] for n in args.qubits]
    for code in codes:
        verify_ideal_schedule(code)
    if args.action != 'reference' and (len(codes) != 1 or not args.cycles or len(args.cycles) != 1):
        parser.error('Plan and score require one code and one cycle count')
    if args.input and args.action != 'score':
        parser.error('Use --input only to score observations')
    if args.input and args.output and args.input.resolve() == args.output.resolve():
        parser.error('The result and observations must have different paths')

    stream = args.output.open('w', encoding='utf8', newline='') if args.output else sys.stdout
    try:
        if args.action == 'reference':
            rng = np.random.default_rng(args.seed)
            case_keys = [(code, duration, p) for code in codes
                         for duration in args.cycles or [1, 2, code.noisy_cycles] for p in args.rates]
            rows = [reference_case(code, duration, p, args.simulations, args.shots,
                                   args.alpha, args.reference_alpha / len(case_keys), rng)
                    for code, duration, p in case_keys]
            output = {'alpha': args.alpha, 'cases': rows}
            if args.simulations:
                output.update(joint_reference_confidence=1 - args.reference_alpha, seed=args.seed)
            json.dump(output, stream, indent=2)
            stream.write('\n')
        else:
            designs = [sector_design(codes[0], args.cycles[0], sector) for sector in 'XZ']
            if args.action == 'plan':
                plan(designs, args.shots, SystemRandom(), stream)
            else:
                if args.input:
                    with args.input.open('r', encoding='utf8', newline='') as observations:
                        result = score(designs, args.shots, args.alpha, observations)
                else:
                    result = score(designs, args.shots, args.alpha, sys.stdin)
                json.dump(result, stream, indent=2)
                stream.write('\n')
    finally:
        if args.output:
            stream.close()


if __name__ == '__main__':
    main()
