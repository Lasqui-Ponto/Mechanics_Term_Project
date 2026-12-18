"""Regression and equation checks; no full parameter sweep in CI."""
import csv
import hashlib
import json
import unittest
from pathlib import Path

import numpy as np

from Thin_Shell_Study.crossover import (
    anchored_prediction, charges, charge_at_second_order, interior_root,
    quadratic_prediction, radial_prediction, sampled_reversals,
)
from Thin_Shell_Study.run_crossover import score
from Thin_Shell_Study.thin_shell_model import ThinShellPoint, solve_charge


BASE = Path(__file__).resolve().parents[1]/"Thin_Shell_Study"/"results"
OUT = BASE/"crossover"


class CrossingTheory(unittest.TestCase):
    def test_ties_and_both_directions(self):
        ms, active = sampled_reversals([[0, 1, 0, 0, -1], [0, 0, 1, 0, 0],
                                         [-1, 0, 1, -1, 1]])
        np.testing.assert_array_equal(ms, [1, 0, 1])
        np.testing.assert_array_equal(active, [0, 0, 2])
        for bad in ([], [1], [1, np.nan]):
            with self.assertRaises(ValueError):
                sampled_reversals(bad)
        self.assertIsNone(interior_root(lambda x: x-2, 2, 4))
        self.assertIsNone(interior_root(lambda x: x-4, 2, 4))
        self.assertEqual(interior_root(lambda x: 3-x, 2, 4), 3)

    def test_distance_criterion_against_nonlinear_gradient(self):
        p = ThinShellPoint(1e5, .3)
        sol = solve_charge(p, tol=2e-6, x_max=100, mesh_points=520, max_nodes=120000)
        ms, active = charges(p)
        r = np.geomspace(1.02, 8, 76)
        q = sol.local_charge_estimators(r)[1]
        self.assertTrue((np.diff(q) < 0).all())
        force = sol.direct_force_ratio(r)
        factor = 2*(1+p.mu_out*r)*np.exp(-p.mu_out*(r-1))
        np.testing.assert_array_equal(abs(ms*factor-force) < abs(active*factor-force),
                                      q > (ms+active)/2)
        cross = interior_root(lambda x: sol.local_charge_estimators(x)[1]-(ms+active)/2,
                              1.02, 20)
        self.assertAlmostEqual(cross, 2.85190, delta=.00005)
        self.assertAlmostEqual(radial_prediction(p), cross, delta=.0002)
        self.assertAlmostEqual(anchored_prediction(p, float(sol.direct_force_ratio(20))),
                               cross, delta=.0002)
        self.assertAlmostEqual(quadratic_prediction(p, sol.q_num), 2.513, delta=.003)
        self.assertIsNone(radial_prediction(ThinShellPoint(100., .001)))
        self.assertIsNone(radial_prediction(p, left=4.))

    def test_quadratic_expression_by_direct_integration(self):
        from scipy.integrate import quad
        # Insert only the quadratic source in the exact exterior kernel.
        mu, s, q = .17, 2., .36
        for x in [1.02, 3., 20.]:
            def integrand(t):
                e = np.exp(-2*mu*(t-x))
                source = 1.5*mu**2*(s*q)**2*np.exp(-mu*(t-1))/t
                return source*((1-e)/(2*mu) + x*e/(1+mu*x))
            self.assertAlmostEqual(charge_at_second_order(mu, s, q, x),
                                   q + quad(integrand, x, np.inf)[0]/s, places=10)

    def test_invalid_inputs_and_empty_overlap(self):
        p = ThinShellPoint(500, .1)
        with self.assertRaises(ValueError):
            anchored_prediction(p, 0)
        with self.assertRaises(ValueError):
            radial_prediction(p, cells=3)
        result = score([dict(reference_x=None, estimate=2.),
                        dict(reference_x=1.4, estimate=None)], "estimate")
        self.assertEqual((result["tp"], result["fp"], result["fn"]), (0, 1, 1))
        self.assertIsNone(result["median_pct"])


class CrossoverTables(unittest.TestCase):
    def test_frozen_data_and_brackets(self):
        archive = BASE/"thin_shell_scan.npz"
        metrics = json.loads((OUT/"metrics.json").read_text(encoding="utf-8"))
        self.assertEqual(hashlib.sha256(archive.read_bytes()).hexdigest(), metrics["scan_sha256"])
        with np.load(archive) as z:
            r, m = z["probe_radii"], z["mu_grid"][..., None]
            high, low = z["q_ms"], z["q_yms"]
            direct = z["alpha_direct"]
            self.assertTrue((high > low).all())
            self.assertTrue((abs(low-z["q_num"]) < abs(high-z["q_num"])).all())
            kernel = 2*(1+m*r)*np.exp(-m*(r-1))
            gap = abs(kernel*low[..., None]-direct)-abs(kernel*high[..., None]-direct)
            forward, reverse = sampled_reversals(gap)
            self.assertEqual((forward.sum(), reverse.sum(), forward.max()), (232, 0, 1))
            self.assertEqual(np.count_nonzero(gap[..., r == 1.5] > 0), 214)
        for name, size in (("grid", 725), ("off_grid", 168)):
            with (OUT/f"{name}.csv").open(encoding="utf-8") as f:
                rows = [{k: (float(v) if v else None) for k, v in row.items()}
                        for row in csv.DictReader(f)]
            self.assertEqual(len(rows), size)
            if name == "grid":
                np.testing.assert_array_equal(forward.ravel(), [v["ms_to_as"] for v in rows])
                for v in rows:
                    if v["ms_to_as"]:
                        self.assertLess(v["bracket_low"], v["reference_x"])
                        self.assertLess(v["reference_x"], v["bracket_high"])
            for model, expected in metrics[name].items():
                for field, value in score(rows, model).items():
                    self.assertAlmostEqual(value, expected[field], places=8)
            fine, coarse = (metrics[name][k] for k in ("radial_x", "coarse_x"))
            self.assertEqual(fine["fp"]+fine["fn"], 0)
            self.assertLess(fine["max_pct"], .05)
            self.assertLess(fine["median_pct"], coarse["median_pct"])
