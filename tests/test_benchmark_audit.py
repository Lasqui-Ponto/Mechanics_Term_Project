"""Targeted checks of the Fig. 12 benchmark; no parameter scans in CI."""
import csv
import json
from pathlib import Path
import unittest

import numpy as np

from Thin_Shell_Study.benchmark_audit import cartesian_gas, cartesian_stencil
from Thin_Shell_Study.physical_model import Chamber, PhysicalParameters, solve_chamber


BASE = Path(__file__).resolve().parents[1]/"Thin_Shell_Study"/"results"/"physical"


def table(stem):
    def value(v):
        if v in ("True", "False"):
            return v == "True"
        return float(v) if v else None

    with (BASE/(stem+".csv")).open(encoding="utf-8") as handle:
        return [{k: value(v) for k, v in row.items()} for row in csv.DictReader(handle)]


class BenchmarkAudit(unittest.TestCase):
    def setUp(self):
        self.p = PhysicalParameters(.0001, 1000.)
        self.a = Chamber(source_radius_m=.01, chamber_radius_m=.05)
        self.data = json.loads((BASE/"physical_metrics.json").read_text(encoding="utf-8"))

    def test_inner_wall_keeps_the_two_interior_meshes(self):
        n = 240
        full = solve_chamber(self.p, self.a, cells_per_region=n)
        steel = solve_chamber(self.p, self.a, cells_per_region=n, fixed_inner_wall=True)
        self.assertEqual(steel.faces_m[-1], self.a.chamber_radius_m)
        np.testing.assert_array_equal(steel.faces_m, full.faces_m[:2*n+1])
        index = self.a.near_m
        ratio = steel.acceleration(index)/full.acceleration(index)
        self.assertGreater(abs(ratio-1.), 1.e-9)
        self.assertLess(abs(ratio-1.), 1.e-6)
        self.assertAlmostEqual(-full.acceleration(index)*1.e10, 5.059314, places=6)

    def test_cubic_reduction_reproduces_full_grid_laplacian(self):
        # For |x|² the full six-neighbor discrete Laplacian is exactly 6.
        k = 25
        sites, w, lap, inner, outer = cartesian_stencil(k, .2)
        i = np.arange(-k, k+1)**2
        rr = i[:,None,None]+i[None,:,None]+i[None,None,:]
        self.assertEqual(w.sum(), np.count_nonzero((rr > 25) & (rr < k*k)))
        np.testing.assert_array_equal(lap@np.ones(len(w)), w*(inner+outer))
        neighbors = sites[:, None, :]+np.vstack((np.eye(3), -np.eye(3)))
        d2 = (neighbors**2).sum(axis=2)
        boundary = np.where((d2 <= 25) | (d2 >= k*k), d2, 0).sum(axis=1)
        np.testing.assert_allclose(lap@(sites**2).sum(axis=1)/w-boundary, -6, atol=1.e-10)
        result = cartesian_gas(self.p, self.a, k)
        self.assertLess(result["max_stencil_residual"], 1.e-9)
        self.assertAlmostEqual(result["acceleration_m_s2"]*1.e10, 4.575243, places=5)

    def test_stored_convergence_and_distinct_samples(self):
        rows = table("benchmark_refinement")
        b = self.data["benchmarks"]
        summary = b["refinement"]
        self.assertEqual([r["cells_per_region"] for r in rows], [120,240,480,960,1920,3840])
        a = np.array([r["acceleration_m_s2"] for r in rows])
        self.assertEqual(a[3], b["acceleration_m_s2"])
        self.assertEqual(a[-1], summary["finest_acceleration_m_s2"])
        changes = abs(a[:-1]/a[1:]-1)
        np.testing.assert_allclose(changes, [r["refinement_change"] for r in rows[1:]])
        self.assertTrue(np.all(np.diff(changes) < 0))
        self.assertLess(changes[-1], 6.e-5)
        np.testing.assert_allclose(a/b["published_acceleration_m_s2"]-1,
                                   [r["difference_from_published"] for r in rows])
        self.assertTrue(5.08 < a[-1]*1.e10 < 5.09)
        self.assertLess(summary["farther_m_s2"], a[-1])
        self.assertGreater(summary["closer_m_s2"], a[-1])
        independent = table("mesh_audit")
        self.assertEqual(len(independent), 13)
        self.assertNotIn((.0001,1000.), [(r["lambda_ev"], r["beta"]) for r in independent])
        self.assertAlmostEqual(max(r["acceleration_relative_change"] for r in independent),
                               self.data["audit"]["max_acceleration_relative_change"])

    def test_curved_and_cartesian_surface_controls(self):
        smooth = table("benchmark_meridian")
        lattice = table("benchmark_cartesian")
        a = smooth[-1]["acceleration_m_s2"]
        self.assertEqual([r["radial"] for r in smooth], [64,128,256])
        self.assertEqual([r["spacing_mm"] for r in lattice], [2,1,.5,.25])
        check = self.data["benchmarks"]["refinement"]
        self.assertLess(abs(a/check["finest_acceleration_m_s2"]-1), .0002)
        np.testing.assert_allclose([r["acceleration_m_s2"]/a-1 for r in lattice],
                                   check["lattice_relative_to_meridian"])
        self.assertTrue(all(r["max_stencil_residual"] < 1.e-9 for r in lattice))
        for r in lattice[-2:]:
            self.assertEqual(f'{r["acceleration_m_s2"]*1.e10:.1f}', "5.0")


if __name__ == "__main__":
    unittest.main()
