import itertools
import unittest
import numpy as np

import study


class PredictionTests(unittest.TestCase):
    def test_zero_and_missing_codes_are_not_negative(self):
        trial = study.SPECS["GSE41998"]
        row = {"age": "33", "er": "positive", "her2stat": "negative", "treatment arm": "Paclitaxel"}
        for code in ["", "0", None]:
            self.assertTrue(study.exclusion_flags(dict(row, pcr=code), trial)["response"])
        self.assertFalse(any(study.exclusion_flags(dict(row, pcr="No"), trial).values()))
        row["treatment arm"] = "Ixabepilone"
        self.assertTrue(study.exclusion_flags(dict(row, pcr="Yes"), trial)["arm"])

    def test_ridge_intercept_unpenalized(self):
        y = np.array([1, 0, 0, 0])
        fit = study.fit(np.ones((4, 1)), y)
        self.assertAlmostEqual(fit[0], np.log(1/3), places=9)

    def test_auc_half_credit_for_ties(self):
        _, result = study.metrics(np.array([0, 1]), np.array([.4, .4]))
        self.assertEqual(result["auc"], .5)

    def test_attainable_bound_exhaustive(self):
        baseline = np.array([.1, .6, .5])
        augmented = np.array([.2, .4, .5])
        ceiling = study.ceiling(baseline, augmented)
        indices = np.array([[0, 0, 1], [1, 1, 2], [0, 1, 2], [2, 1, 2]])
        maxima = []
        for y in itertools.product([0, 1], repeat=len(baseline)):
            differences = np.log(np.where(y, augmented/baseline, (1-augmented)/(1-baseline)))
            self.assertTrue(np.all(differences <= ceiling + 1e-14))
            maxima.append(np.quantile(differences[indices].mean(axis=1), .975))
        self.assertAlmostEqual(max(maxima), np.quantile(ceiling[indices].mean(axis=1), .975))

    def test_decision_strict_inequalities_and_direction(self):
        self.assertEqual(study.decision(-.001, .0099, .5), "weakened")
        self.assertEqual(study.decision(-.001, .010, .5), "inconclusive")
        self.assertEqual(study.decision(.011, .012, -.2), "inconclusive")
        self.assertEqual(study.decision(.011, .012, .2), "supported")

    def test_insufficient_event_floor(self):
        with self.assertRaises(ValueError):
            study.outcomes("GSE41998", ["Yes"]*14 + ["No"]*98)
