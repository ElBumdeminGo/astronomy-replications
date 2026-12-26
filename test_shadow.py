"""Independent finite-enumeration checks for the Earth-shadow count tests."""

import itertools
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.stats import binom

from shadow import (
    Plate, analyze, conditional_interval, conditional_pmf, information,
    read_plates, tipping_gamma, worst_share,
)


def enumerate_counts(plates, rho=1.0, bias=1.0):
    """Enumerate individual detection labels without binomial convolutions."""
    probs = []
    for p in plates:
        if not (p.a and p.b and p.u > p.v):
            continue
        a = p.a * bias * (1 + p.u * (rho - 1))
        b = p.b * (1 + p.v * (rho - 1))
        probs.extend([a / (a + b)] * (p.x + p.y))
    mass = np.zeros(len(probs) + 1)
    for labels in itertools.product([0, 1], repeat=len(probs)):
        mass[sum(labels)] += math.prod(
            q if label else 1 - q for q, label in zip(probs, labels)
        )
    return mass


class InputTests(unittest.TestCase):
    def test_invalid_plates(self):
        for args in [
            (" ", 1, 1, 0, 0), ("A", 0, 0, 0, 0), ("A", -1, 2, 0, 0),
            ("A", 0, 1, 1, 0), ("A", 1, 0, 0, 1), ("A", 1, 1, -1, 0),
            ("A", 1, 1, True, 0), ("A", 1, 1, 0, 0.5),
            ("A", math.nan, 2, 0, 0), ("A", 1, math.inf, 0, 0),
            ("A", 1, 1, 0, 0, 0.1, 0.2), ("A", 1, 1, 0, 0, 1.2, 0),
            ("A", 1, 1, 0, 0, 0.5, math.nan),
        ]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                Plate(*args)

    def test_csv(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "plates.csv"
            header = "plate,a,b,x,y\n"
            path.write_text(header + " A ,3,2,1,0\n", encoding="utf-8-sig")
            self.assertEqual(read_plates(path), [Plate("A", 3, 2, 1, 0)])
            path.write_text("plate,a,b,x,y,u,v\nA,2,3,0,1,.7,.3\n", encoding="utf-8")
            self.assertEqual(read_plates(path), [Plate("A", 2, 3, 0, 1, .7, .3)])
            for content in [
                "", header, "plate,a,b,y,x\nA,1,1,0,0\n",
                header + "A,1,1,0,0\n A ,1,1,0,0\n", header + "A,1,1,0\n",
                header + "A,1,1,0,0,1\n", header + "A,1,1,0.5,0\n",
            ]:
                path.write_text(content, encoding="utf-8")
                with self.subTest(content=content), self.assertRaises(ValueError):
                    read_plates(path)

    def test_invalid_settings(self):
        plates = [Plate("A", 2, 1, 1, 1)]
        for kw in [
            {"gamma": .9}, {"gamma": math.inf}, {"delta": math.nan},
            {"delta": .5}, {"alpha": 0}, {"alpha": 1}, {"alternative": 1},
            {"alternative": 0},
        ]:
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                analyze(plates, **kw)
        with self.assertRaises(ValueError):
            analyze([])


class PooledTests(unittest.TestCase):
    def test_all_rate_and_bias_corners(self):
        plates = [Plate("A", 1, 5, 1, 2), Plate("B", 7, 1, 0, 1),
                  Plate("C", 0, 4, 0, 1), Plate("D", 2, 0, 2, 0),
                  Plate("E", 1, 2, 0, 0)]
        for gamma, delta in [(1, 1), (4, 1), (1, 2), (3.7, 1.4)]:
            shares = []
            for rates in itertools.product([1, gamma], repeat=len(plates)):
                b = sum(p.b * r for p, r in zip(plates, rates))
                for biases in itertools.product([1 / delta, delta], repeat=len(plates)):
                    a = sum(p.a * r * d for p, r, d in zip(plates, rates, biases))
                    shares.append(a / (a + b))
            with self.subTest(gamma=gamma, delta=delta):
                self.assertAlmostEqual(worst_share(plates[::-1], gamma, delta),
                                       min(shares), places=13)

    def test_tipping_gamma_inverts_pooled_tail(self):
        plates = [Plate("A", 1, 0, 1, 0), Plate("B", 0, 2, 0, 60),
                  Plate("C", 1, 4, 1, 5)]
        alpha, delta = .03, 1.6
        limit = tipping_gamma(plates, alpha, delta)
        self.assertGreater(limit, 1)
        self.assertTrue(math.isfinite(limit))

        def tail(g):
            return binom.cdf(2, 67, worst_share(plates, g, delta))

        self.assertAlmostEqual(tail(limit), alpha, places=11)
        self.assertLess(tail(limit * .999), alpha)
        self.assertGreater(tail(limit * 1.001), alpha)

    def test_tipping_outcomes(self):
        self.assertIsNone(tipping_gamma([Plate("A", 1, 1, 2, 2)]))
        self.assertIsNone(tipping_gamma([Plate("A", 1, 1, 2, 0)]))
        self.assertEqual(tipping_gamma([Plate("A", 1, 1, 0, 10)]), math.inf)


class ConditionalTests(unittest.TestCase):
    def setUp(self):
        self.plates = [
            Plate("A", 3, 4, 1, 2), Plate("B", 5, 1, 1, 1, .8, .3),
            Plate("C", 6, 8, 0, 2), Plate("D", 1, 0, 4, 0),
            Plate("E", 2, 3, 1, 1, .25, .25), Plate("F", 1, 6, 0, 0),
        ]

    def test_pmf_vs_all_labelings(self):
        for rho, bias in [(1, 1), (.31, .8), (2, 1.5)]:
            with self.subTest(rho=rho, bias=bias):
                np.testing.assert_allclose(
                    conditional_pmf(self.plates, math.log(rho), math.log(bias)),
                    enumerate_counts(self.plates, rho, bias), atol=1e-14,
                )

    def test_rejection_size_power_and_information(self):
        alpha, delta, rho = .1, 1.2, .5
        result = analyze(self.plates, delta=delta, alpha=alpha,
                         alternative=rho)["conditional"]
        null = enumerate_counts(self.plates, bias=1 / delta)
        alternative = enumerate_counts(self.plates, rho)
        critical = max(i for i in range(-1, len(null)) if sum(null[:i + 1]) <= alpha)
        self.assertEqual(result["informative_plates"], 3)
        self.assertEqual((result["x"], result["n"]), (2, 7))
        self.assertEqual(result["reject_at_or_below"], critical)
        self.assertAlmostEqual(result["p_deficit_max"], sum(null[:3]))
        self.assertAlmostEqual(result["size_max"], sum(null[:critical + 1]))
        self.assertAlmostEqual(result["power_at_alternative_unbiased"],
                               sum(alternative[:critical + 1]))
        self.assertAlmostEqual(information(self.plates), 5 * 12 / 49 + 2 * 5 / 36 * .5**2)

    def test_no_within_plate_contrast(self):
        for plates in [[Plate("A", 1, 1, 0, 0)],
                       [Plate("A", 1, 0, 2, 0), Plate("B", 0, 1, 0, 9)],
                       [Plate("A", 1, 2, 4, 6, .4, .4)]]:
            result = analyze(plates)["conditional"]
            self.assertEqual(result["reject_at_or_below"], -1)
            self.assertEqual(result["p_deficit_max"], 1)
            self.assertEqual(result["rate_interval"], [0, "unbounded"])
            self.assertEqual(result["power_at_alternative_unbiased"], 0)
            self.assertEqual(information(plates), 0)

    def test_interval_inverts_both_tails_with_partial_shadow(self):
        # At rho=0, plate B can still supply two successes. Use k=3 for
        # an interior lower endpoint and check the k=2 boundary separately.
        self.assertEqual(conditional_interval(self.plates, alpha=.1, delta=1.6)[0], 0)
        plates = [Plate("A", 3, 4, 2, 1), *self.plates[1:]]
        lo, hi = conditional_interval(plates, alpha=.1, delta=1.6)
        self.assertAlmostEqual(sum(enumerate_counts(plates, lo, 1.6)[3:]), .05)
        self.assertAlmostEqual(sum(enumerate_counts(plates, hi, 1 / 1.6)[:4]), .05)
        unbiased_lo, unbiased_hi = conditional_interval(plates, alpha=.1)
        self.assertLess(lo, unbiased_lo)
        self.assertGreater(hi, unbiased_hi)

    def test_joint_rule_uses_shadow_only_offset(self):
        plates = [Plate("A", 1, 1, 1, 7), Plate("B", 1, 0, 3, 0),
                  Plate("C", 0, 1, 0, 4)]
        result = analyze(plates, alternative=.5)
        self.assertEqual(result["pooled"]["reject_at_or_below"], 3)
        self.assertEqual(result["conditional"]["reject_at_or_below"], 1)
        joint = result["require_both"]
        self.assertEqual(joint["reject_if_informative_x_at_or_below"], 0)
        self.assertAlmostEqual(joint["conditional_power_at_alternative_unbiased"],
                               (2 / 3)**8)
        self.assertIsNone(analyze(self.plates)["require_both"])

    def test_single_plate_closed_form_boundaries(self):
        # For x = 0 the upper endpoint solves (1 + rho*a/(delta*b))^-n = alpha/2.
        delta, alpha, n = 2, .05, 7
        t = (alpha / 2) ** (-1 / n) - 1
        lo, hi = conditional_interval([Plate("A", 3, 2, 0, n)], alpha, delta)
        self.assertEqual(lo, 0)
        self.assertAlmostEqual(hi, 2 * delta * t / 3)
        lo, hi = conditional_interval([Plate("A", 3, 2, n, 0)], alpha, delta)
        self.assertAlmostEqual(lo, 2 / (3 * delta * t))
        self.assertEqual(hi, math.inf)

    def test_partial_duty_cycle_limits_and_empty_interval(self):
        plate = Plate("A", 1, 1, 0, 20, .6, .4)
        for t, q in [(-math.inf, .4), (math.inf, .6)]:
            np.testing.assert_allclose(conditional_pmf([plate], t),
                                       binom.pmf(np.arange(21), 20, q))
        self.assertIsNone(conditional_interval([plate]))
        self.assertIsNone(conditional_interval([Plate("B", 1, 1, 20, 0, .6, .4)]))


if __name__ == "__main__":
    unittest.main()
