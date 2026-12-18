"""Fast manufactured solutions, off-grid roots and saved-result invariants."""
from dataclasses import replace
import csv
import json
import unittest

import numpy as np
from scipy.sparse.linalg import spsolve

from Thin_Shell_Study.axisymmetric import make_mesh, solve_meridian
from Thin_Shell_Study.observability_figures import tex_numbers
from Thin_Shell_Study.physical_model import (
    Chamber, PhysicalParameters, solar_differential_prediction, solve_chamber,
)
from Thin_Shell_Study.run_observability import (
    HERE, OUT, INPUTS, crossing_bracket, fingerprint, refine_slice, summarize_boundaries,
)


class MeridianTests(unittest.TestCase):
    def test_nonspherical_harmonic_solution_converges(self):
        # z^2-s^2/2 is harmonic in *three* dimensions. A missing s weight
        # in the meridian weak form turns it into a non-harmonic polynomial.
        errors = []
        chamber = Chamber()
        for n in (16, 32, 64):
            m = make_mesh(chamber, n, .071)
            expected = (m.z**2 - m.s**2/2).ravel()
            actual = expected.copy()
            actual[m.free] = 0
            actual[m.free] = spsolve(m.stiffness[m.free][:,m.free],
                                     -(m.stiffness @ actual)[m.free])
            errors.append(np.sqrt(np.average((expected-actual)**2, weights=m.volume)))
        self.assertLess(errors[-1], .0003)
        self.assertTrue(all(b < a/3 for a, b in zip(errors, errors[1:])))
        radius = chamber.chamber_radius_m
        expected_volume = .071/(4*radius) - (chamber.source_radius_m/radius)**3/3
        self.assertAlmostEqual(m.volume.sum(), expected_volume, delta=1.e-6)

    def test_spherical_limit_and_cylinder_direction(self):
        p, c = PhysicalParameters(), Chamber()
        sphere = solve_meridian(make_mesh(c, 64), p, c)
        cylinder = solve_meridian(make_mesh(c, 64, .071), p, c)
        reference = -solve_chamber(p, c, cells_per_region=320).acceleration(c.near_m)
        self.assertLess(abs(sphere.inward(c.near_m)/reference - 1), .005)
        self.assertLess(sphere.inward(.030), 0)
        self.assertGreater(cylinder.inward(.030), 0)
        self.assertGreater(cylinder.field_ev.min(), 0)
        self.assertLess(cylinder.residual, 1e-8)
        with self.assertRaises(ValueError):
            cylinder.inward(c.chamber_radius_m + .001)

    def test_inputs_and_iteration_limits(self):
        p, c = PhysicalParameters(), Chamber()
        for n, h in ((8, .071), (33, .071), (32, .015), (32, np.nan)):
            with self.assertRaises(ValueError):
                make_mesh(c, n, h)
        m = make_mesh(c, 32, .071)
        with self.assertRaises(ValueError):
            solve_meridian(m, p, replace(c, source_radius_m=.010))
        with self.assertRaises(RuntimeError):
            solve_meridian(m, p, c, max_iterations=1)


class ThresholdTests(unittest.TestCase):
    def test_root_not_confused_with_nearest_grid_sample(self):
        def solve(p, cells):
            return None, None, dict(a_sphere_m_s2=p.beta**2, a_thin_m_s2=2*p.beta**2,
                                    scaling_checks_pass=p.beta > 1.5,
                                    approximation_bias_over_reported_uncertainty=p.beta**2/4)
        rows = [dict(beta=b, a_sphere_m_s2=b*b, a_thin_m_s2=2*b*b) for b in (1, 3, 5)]
        check = refine_slice(.0024, rows, 16., solve, 480)
        self.assertAlmostEqual(check["beta_sphere"], 4., places=7)
        self.assertAlmostEqual(check["beta_thin"], np.sqrt(8), places=7)
        self.assertAlmostEqual(check["bias_over_u_at_sphere"], 4., places=7)
        rejected = refine_slice(.0024, rows, 4., solve, 480)
        self.assertFalse(rejected["both_pass"])
        self.assertIsNone(rejected["shift_percent"])
        self.assertIsNone(crossing_bracket(rows, "a_sphere_m_s2", 26.))
        with self.assertRaises(ValueError):
            crossing_bracket(rows[::-1], "a_sphere_m_s2", 4.)

    def test_screened_solar_scaling(self):
        inputs = json.loads((HERE/"physical_inputs.json").read_text(encoding="utf-8"))["solar"]
        p = PhysicalParameters(beta=1.)
        def amplitude(p):
            row = solar_differential_prediction(p, inputs)
            self.assertTrue(row["long_range_screened"])
            x = row["m_au"]
            return row["eta"] / ((1+x)*np.exp(-x))
        self.assertAlmostEqual(amplitude(replace(p,beta=2))/amplitude(p), .5, places=10)
        self.assertAlmostEqual(amplitude(replace(p,lambda_ev=p.lambda_ev*2))/amplitude(p),
                               2**5, places=9)

    def test_source_and_report_consistency(self):
        metrics = json.loads((OUT/"metrics.json").read_text(encoding="utf-8"))
        self.assertEqual(metrics["source_sha256"], {k:fingerprint(HERE/k) for k in INPUTS})
        self.assertEqual((OUT/"numbers.tex").read_text(encoding="utf-8"), tex_numbers(metrics))
        with (OUT/"threshold_roots.csv").open(encoding="utf-8") as stream:
            table = list(csv.DictReader(stream))
        rows = [{k: (v == "True" if v in ("False", "True") else float(v) if v else None)
                 for k, v in r.items()} for r in table]
        self.assertEqual(len(rows), 52)
        for row in rows:
            self.assertEqual(row["both_pass"], row["thin_passes"] and row["sphere_passes"])
            if row["both_pass"]:
                self.assertAlmostEqual(row["shift_percent"],
                                       100*(row["beta_thin"]/row["beta_sphere"]-1))
            else:
                self.assertIsNone(row["shift_percent"])
        b = metrics["boundaries"]
        self.assertEqual(b, summarize_boundaries(rows, b["cells"], metrics["geometry"]["lambda_ev"]))
        self.assertEqual(b, summarize_boundaries(rows[::-1], b["cells"], metrics["geometry"]["lambda_ev"]))
        with self.assertRaises(ValueError):
            summarize_boundaries(rows[1:], b["cells"], metrics["geometry"]["lambda_ev"])
        self.assertLess(b["max_root_residual"], 1e-7)
        self.assertLess(b["max_refinement_pp"], .15)
        self.assertEqual(b["checked"], 21)
        g = metrics["geometry"]
        self.assertLess(g["max_refinement_percent"], .1)
        self.assertLess(abs(g["sphere_fem_vs_fvm_percent"]), .1)
        with (OUT/"geometry_audit.csv").open(encoding="utf-8") as stream:
            fine = {r["shape"]:r for r in csv.DictReader(stream)
                    if int(r["n_radial"]) == g["n_radial"]}
        for shape in ("sphere", "cylinder"):
            for key in ("inward_near_m_s2", "inward_at_30mm_m_s2", "zero_radius_m"):
                self.assertEqual(float(fine[shape][key]), g[shape][key])
        self.assertAlmostEqual(g["sphere_excess_percent"], 100*(
            g["sphere"]["inward_near_m_s2"]/g["cylinder"]["inward_near_m_s2"]-1))
