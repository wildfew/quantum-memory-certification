"""Finite enumeration checks for the local Gibbs certificate in Sec. III D."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, exp, log, prod, sqrt
import unittest


LETTERS = range(4)
SITES = tuple(range(4))
Q_LETTER = (0.79, 0.07, 0.08, 0.06)
POTENTIALS = {
    (0,): lambda a: .12 * (a == 1),
    (0, 1, 2): lambda a, b, c: .24 * ((a + b + c) % 4 == 1),
    (2, 3): lambda a, b: -.17 * (a == b),
}


def subsets(sites):
    for size in range(len(sites) + 1):
        yield from combinations(sites, size)


def product_law(letter, size):
    return {word: prod(letter[a] for a in word) for word in product(LETTERS, repeat=size)}


def marginal(law, sites):
    result = {}
    for word, mass in law.items():
        key = tuple(word[i] for i in sites)
        result[key] = result.get(key, 0) + mass
    return result


def total_variation(left, right):
    return sum(abs(mass - right[key]) for key, mass in left.items()) / 2


def jeffreys(left, right):
    return sum((mass - right[key]) * log(mass / right[key]) for key, mass in left.items())


def anchored_term(log_density, word, scope):
    return sum(
        (-1) ** (len(scope) - len(part))
        * log_density[tuple(word[i] if i in part else 0 for i in SITES)]
        for part in subsets(scope)
    )


class GibbsTests(unittest.TestCase):
    def setUp(self):
        self.reference = product_law(Q_LETTER, len(SITES))
        weights = {
            word: mass * exp(sum(value(*(word[i] for i in scope))
                                 for scope, value in POTENTIALS.items()))
            for word, mass in self.reference.items()
        }
        normalizer = sum(weights.values())
        self.law = {word: mass / normalizer for word, mass in weights.items()}
        self.blankets = {
            i: tuple(j for j in SITES if j != i and any(i in scope and j in scope
                                                        for scope in POTENTIALS))
            for i in SITES
        }

    def test_local_resampling_identity_and_bounds(self):
        log_density = {word: log(mass / self.reference[word]) for word, mass in self.law.items()}
        scopes = tuple(POTENTIALS) + tuple((i,) for i in SITES)
        epsilon = max(total_variation(marginal(self.law, scope), marginal(self.reference, scope))
                      for scope in scopes)
        degree = max(map(len, self.blankets.values()))
        interaction_order = max(map(len, scopes))
        kappa = min(Q_LETTER)
        for i in SITES:
            other_sites = tuple(j for j in SITES if j != i)
            outside = marginal(self.law, other_sites)
            kappa = min(kappa, min(mass / outside[tuple(word[j] for j in other_sites)]
                                   for word, mass in self.law.items()))

        scope_factor = sum(2 ** (size + 1) * comb(degree, size)
                           for size in range(interaction_order))
        for i, blanket in self.blankets.items():
            with self.subTest(site=i):
                other_sites = tuple(j for j in SITES if j != i)
                outside = marginal(self.law, other_sites)
                replaced = {word: Q_LETTER[word[i]] * outside[tuple(word[j] for j in other_sites)]
                            for word in self.law}
                divergence = jeffreys(self.law, replaced)
                self.assertAlmostEqual(divergence, sum((mass - replaced[word]) * log_density[word]
                                                      for word, mass in self.law.items()), places=13)

                blanket_law = marginal(self.law, blanket)
                local_law = marginal(self.law, (i, *blanket))
                local_reference = dict(enumerate(Q_LETTER))
                max_deviation = 0
                expected_divergence = 0
                for context, mass in blanket_law.items():
                    conditional = {a: local_law[(a, *context)] / mass for a in LETTERS}
                    max_deviation = max(max_deviation, total_variation(conditional, local_reference))
                    expected_divergence += mass * jeffreys(conditional, local_reference)
                self.assertAlmostEqual(divergence, expected_divergence, places=13)

                local_energy = 0
                for scope in subsets(SITES):
                    if i not in scope:
                        continue
                    values = {word: anchored_term(log_density, word, scope) for word in self.law}
                    norm = max(abs(value) for value in values.values())
                    if not any(set(scope).issubset(allowed) for allowed in scopes):
                        self.assertLess(norm, 1e-13)
                    self.assertLessEqual(norm, 2 ** len(scope) * max_deviation / kappa)
                    local_energy += sum((self.law[word] - replaced[word]) * value
                                        for word, value in values.items())
                self.assertAlmostEqual(divergence, local_energy, places=13)
                self.assertGreater(divergence, 0)
                self.assertLessEqual(4 * kappa ** degree * max_deviation ** 2, divergence)
                self.assertLessEqual(divergence, 4 * epsilon * max_deviation * scope_factor / kappa)

    def test_one_site_odds_and_fault_domination(self):
        oscillations = {}
        for scope, value in POTENTIALS.items():
            values = [value(*letters) for letters in product(LETTERS, repeat=len(scope))]
            if len(scope) > 1:
                oscillations[scope] = max(values) - min(values)
        strength = max(sum(osc for scope, osc in oscillations.items() if i in scope) for i in SITES)
        odds_ratio = exp(2 * strength)
        cap = 0
        for i, blanket in self.blankets.items():
            marg = marginal(self.law, (i,))
            reference_fault = 1 - marg[(0,)]
            local_cap = odds_ratio * reference_fault / (1 - reference_fault + odds_ratio * reference_fault)
            context_marginal = marginal(self.law, blanket)
            local_marginal = marginal(self.law, (i, *blanket))
            for context, mass in context_marginal.items():
                fault = 1 - local_marginal[(0, *context)] / mass
                self.assertLessEqual(fault, local_cap)
                cap = max(cap, fault)
        self.assertLess(cap, 0.5)
        for scope in subsets(SITES):
            if not scope:
                continue
            size = len(scope)
            enough_faults = sum(mass for word, mass in self.law.items()
                                if 2 * sum(word[i] != 0 for i in scope) >= size)
            self.assertLessEqual(enough_faults, (2 * sqrt(cap * (1 - cap))) ** size)

    def test_blanket_bound_can_be_tight(self):
        letter = (Fraction(7, 10), Fraction(1, 10), Fraction(1, 10), Fraction(1, 10))
        reference = product_law(letter, 2)
        law = reference.copy()
        perturbation = Fraction(1, 200)
        law[1, 1] += perturbation
        law[0, 1] -= perturbation
        epsilon = total_variation(law, reference)
        context_mass = marginal(law, (1,))[(1,)]
        conditional_fault = 1 - law[0, 1] / context_mass
        self.assertEqual(conditional_fault, 1 - letter[0] + epsilon / letter[1])

    def test_proper_marginals_can_hide_a_higher_order_interaction(self):
        letter = (Fraction(7, 10), Fraction(1, 10), Fraction(1, 10), Fraction(1, 10))
        reference = product_law(letter, 3)
        fault_rate = 1 - letter[0]
        strength = Fraction(1, 2)
        score = {word: prod((a != 0) - fault_rate for a in word) for word in reference}
        law = {word: mass * (1 + strength * score[word]) for word, mass in reference.items()}

        for scope in subsets((0, 1, 2)):
            if len(scope) < 3:
                self.assertEqual(marginal(law, scope), marginal(reference, scope))
        self.assertEqual(sum(mass * score[word] for word, mass in law.items()),
                         strength * (fault_rate * (1 - fault_rate)) ** 3)


if __name__ == "__main__":
    unittest.main()
