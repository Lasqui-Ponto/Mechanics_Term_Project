"""Small independent checks alongside regression tests on saved reversal data."""
import csv
import hashlib
import json
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from Thin_Shell_Study.crossover import ExteriorGrid, charges, radial_prediction, sampled_reversals
from Thin_Shell_Study.reversal import (
    PowerSphere, bch, bch_leading, error_crossing, force_kernel, lbu, limiting_radius,
    power_force, thin_pairs,
)
from Thin_Shell_Study.run_reversal import (
    PAIRS, POWERS, agreement, lit_metrics, power_metrics, tex_numbers,
)
from Thin_Shell_Study.thin_shell_model import ThinShellPoint, solve_charge

BASE = Path(__file__).resolve().parents[1]/"Thin_Shell_Study"/"results"
OUT = BASE/"reversal"


def read_rows(name):
    with (OUT/f"{name}.csv").open(encoding="utf-8") as f:
        return [{k: (v if k == "sample" else float(v) if v else None)
                 for k, v in r.items()} for r in csv.DictReader(f)]


class Theory(unittest.TestCase):
    def test_bch_field_and_lbu_surface_matching(self):
        for delta, mu in [(1.e5, .02), (5.e4, .03)]:
            p = ThinShellPoint(delta, mu)
            tb, qb = bch(p)
            tl, ql = lbu(p)
            s = p.charge_scale
            self.assertAlmostEqual(tb**2, 1-4/(mu**2*delta))
            self.assertAlmostEqual(bch_leading(p), 6*np.exp(-mu)/(mu**2*delta))
            for x in (1.5, 20.):
                # Differentiate the original center-referenced exterior numerically.
                def field(r):
                    return 1-s*(1-tb**3)*np.exp(-mu*r)/r
                dx = x*1.e-5
                force = (field(x+dx)-field(x-dx))*x*x/(s*dx)
                self.assertAlmostEqual(force, force_kernel(p, x)*qb, places=8)
            self.assertAlmostEqual(1-s*ql, p.phi_core_ratio+s*(.5+tl**3-1.5*tl**2))
            self.assertAlmostEqual(ql*(1+mu), 1-tl**3)
            self.assertTrue(0 < tb < 1 and 0 < tl < 1)
            np.testing.assert_allclose(thin_pairs(p), [charges(p), (ql, qb)], rtol=1.e-10)
        weak = ThinShellPoint(100., .01)
        self.assertEqual(lbu(weak), (0., 1/1.01))
        with self.assertRaises(ValueError):
            bch(weak)
        with self.assertRaises(ValueError):
            bch(PowerSphere(1.e5, .03, n=2.))

    def test_direct_force_on_the_published_pair(self):
        p = ThinShellPoint(1.e5, .02)
        force = solve_charge(p, x_max=500, tol=2.e-6, mesh_points=520).direct_force_ratio
        pair = lbu(p)[1], bch(p)[1]
        root = error_crossing(p, force, pair)
        self.assertAlmostEqual(root, 9.95, delta=.01)
        self.assertLess(abs(radial_prediction(p, 2048, pair=pair)/root-1), .0002)
        self.assertAlmostEqual(force(root)/force_kernel(p, root), sum(pair)/2)
        self.assertIsNone(error_crossing(p, force, pair, right=5.))
        with self.assertRaises(ValueError):
            error_crossing(p, force, pair[::-1])

    def test_power_normalization_and_direct_gradient(self):
        with self.assertRaises(ValueError):
            PowerSphere(100., .1, n=0.)
        x = np.geomspace(1.02, 20., 101)
        for n in POWERS:
            p = PowerSphere(1.e3, .2, n=n)
            self.assertAlmostEqual(p.phi_core_ratio**(-n-1), p.density_contrast)
            self.assertAlmostEqual(p.mu_in**2, p.mu_out**2*p.phi_core_ratio**(-n-2))
            self.assertAlmostEqual(p.epsilon*3*p.charge_scale, 1-p.phi_core_ratio)
            direct = power_force(p)
            self.assertTrue(np.all(np.diff(direct(x)/force_kernel(p, x)) < 0))
            root = error_crossing(p, direct, charges(p))
            self.assertAlmostEqual(root, radial_prediction(p), delta=.002)
            if n == 1.:
                original = solve_charge(ThinShellPoint(1.e3, .2), x_max=100, tol=2.e-6)
                np.testing.assert_allclose(direct(x), original.direct_force_ratio(x), rtol=1.e-5)

    def test_positive_mass_alone_does_not_suffice(self):
        x = np.linspace(1., 10., 301)
        y = np.exp(1-x)
        g = 1+.1*y*(1-y)
        dg, ddg = .1*(2*y*y-y), .1*(y-4*y*y)
        mass = 1+(ddg-2*(1+1/(x*(1+x)))*dg)/g
        self.assertTrue(0 < mass.min() < 1 < mass.max())
        self.assertEqual(sampled_reversals(abs(1/g-1)-abs(1.025/g-1)), (1, 1))
        for n in POWERS:
            d = np.sqrt((n+1)*(n+2))
            u = np.linspace(.2, .999, 101)
            ratio = (d*np.exp(d*(u-1))+(n+1)*u**(-n-2))/(n+1+d)
            self.assertTrue(np.all(ratio > 1))

    def test_limit_by_integrals_not_exponential_integral_library(self):
        z = limiting_radius()
        log3 = quad(lambda v: np.exp(-v)*(-np.expm1(-2*v))/v, 0., np.inf)[0]
        g = quad(lambda t: np.exp(-t)*(1+(z-1)/(1+z)*np.exp(-2*(t-z)))/t, z, np.inf)[0]
        self.assertAlmostEqual(log3, np.log(3), places=11)
        self.assertAlmostEqual(g, log3-2/3, places=11)
        self.assertAlmostEqual(z, .5520928681426, places=10)
        for pair in thin_pairs(PowerSphere(1.e16, 1.e-4)):
            scaled = sum(pair)/2*(1.e8/6.)
            self.assertAlmostEqual((1-scaled)/1.e-4, .5, delta=.001)

    def test_anchor_certificate_and_tangent(self):
        recorded = min(read_rows("anchor"), key=lambda r: abs(r["delta"]-1.e5)+abs(r["mu"]-.03))
        p = ThinShellPoint(recorded["delta"], recorded["mu"])
        alpha = recorded["alpha_20"]
        grid = ExteriorGrid(p, alpha)
        bound, q = grid.contraction()
        self.assertTrue(0 < q < 1)
        c, d = grid.transforms(grid.source(bound))
        self.assertGreater(grid.outer, c[grid.b]+d[grid.b])
        self.assertLess(grid.outer+c[0], bound)
        root, kappa, _ = grid.iterate(tangent=True)
        lo, hi = [ExteriorGrid(p, alpha*(1+i*1.e-7)).iterate()[0] for i in (-1, 1)]
        self.assertAlmostEqual(kappa*root*2.e-7/(hi-lo), 1., delta=.002)
        self.assertAlmostEqual(kappa, recorded["kappa"], delta=1.e-6)
        with self.assertRaises(ValueError):
            ExteriorGrid(PowerSphere(100., .1, n=2.), alpha)


class Tables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((OUT/"metrics.json").read_text(encoding="utf-8"))

    def test_provenance_and_report(self):
        self.assertEqual(self.data["scan_sha256"],
                         hashlib.sha256((BASE/"thin_shell_scan.npz").read_bytes()).hexdigest())
        self.assertEqual(tex_numbers(self.data), (OUT/"numbers.tex").read_text(encoding="utf-8"))
        rows = read_rows("anchor")
        for kind, count, passing in [("grid", 725, 655), ("off_grid", 168, 157)]:
            summary = self.data["anchor"][kind]
            raw = BASE/"crossover"/f"{kind}.csv"
            # CSV checkouts may use CRLF; hash the canonical LF representation.
            digest = hashlib.sha256(raw.read_text(encoding="utf-8").encode()).hexdigest()
            self.assertEqual(digest, summary["input_sha256"])
            sub = [r for r in rows if r["sample"] == kind]
            self.assertEqual(len(sub), count)
            self.assertEqual(sum(r["contraction"] is not None for r in sub), passing)
            self.assertTrue(all(0 < r["contraction_from_2"] < 1 for r in sub))
            roots = [r for r in sub if r["anchor_x"] is not None]
            self.assertLess(max(r["fd_relative"] for r in roots), .0011)
            self.assertAlmostEqual(np.median([r["kappa"] for r in roots]), summary["kappa"]["median"])

    def test_literature_statistics_and_direction(self):
        rows = read_rows("literature")
        for kind, count, fewer in [("grid", 17, 9), ("midpoints", 12, 4)]:
            sub = [r for r in rows if r["sample"] == kind]
            values = lit_metrics(sub)
            self.assertEqual(len(sub), count)
            self.assertEqual(values["crossings"], self.data["literature"][kind]["crossings"])
            self.assertEqual(values["crossings"]["lbu_lead"], fewer)
            self.assertEqual(values["crossings"]["as_pv"], 0)
            self.assertLess(values["compare"]["fem_x"]["max_pct"], .002)
            self.assertEqual(sum(r["lbu_lead_x"] is not None and r["q_lbu"] > r["q_lead"]
                                 for r in sub), 6 if kind == "grid" else 2)
            for r in sub:
                p = ThinShellPoint(r["delta"], r["mu"])
                self.assertLess(p.epsilon, .1)
                self.assertTrue(p.mu_in > 10 and p.mu_out < .035)
                self.assertAlmostEqual(lbu(p)[1], r["q_lbu"])
                self.assertAlmostEqual(bch(p)[1], r["q_bch"])
                self.assertTrue(r["q_lbu"] > r["q_bch"])
                self.assertTrue(r["delta_mid_pct"] > 0 and r["lbu_bch_x"] < r["ms_as_x"])
                for k in PAIRS:
                    self.assertTrue(r[k+"_x"] is None or 1.02 < r[k+"_x"] < 20.)

    def test_unchanged_control_mask_and_distinct_radial_weight(self):
        rows = read_rows("controls")
        with np.load(BASE/"thin_shell_scan.npz") as z:
            mu, x = z["mu_grid"][..., None], z["probe_radii"]
            actual = z["alpha_direct"]
            kernel = 2*(1+mu*x)*np.exp(-mu*(x-1))
            errors = {k: abs(kernel*z[k][..., None]-actual) for k in
                      ("q_ms", "q_point_ms", "q_yms")}
            for key, i, j in [("ms_as", "q_ms", "q_yms"), ("ms_pv", "q_ms", "q_point_ms"),
                              ("as_pv", "q_yms", "q_point_ms")]:
                difference = errors[j]-errors[i]
                switched = (difference[..., 0] > 0) & (difference[..., -1] < 0)
                np.testing.assert_array_equal(switched.ravel(), [r[key] for r in rows])
        self.assertEqual(sum(r["as_pv"] for r in rows), 62)
        self.assertEqual(sum(r["ms_as"] for r in rows), 232)
        self.assertTrue(all(r["ms_as"] == r["ms_pv"] for r in rows))

    def test_power_and_distance_tables(self):
        rows = read_rows("powers")
        self.assertEqual(len(rows), 80)
        for n, count in zip(POWERS, (11, 13, 9, 9)):
            data = power_metrics([row for row in rows if row["n"] == n])
            self.assertEqual(data["reversals"], count)
            self.assertEqual(data["increases"]+data["multiple"]+data["reverse"], 0)
            self.assertEqual(data["fine"]["both"], count)
            self.assertEqual(data["fine"]["extra"]+data["fine"]["missed"], 0)
            self.assertLess(data["fine"]["max_pct"], .011)
        ext = read_rows("extended")
        self.assertEqual(sum(r["lbu_bch_x"] is not None for r in ext), 4)
        self.assertEqual(agreement(ext, "fem_x", "long_x")["both"], 12)
        self.assertLess(agreement(ext, "fem_x", "long_x")["max_pct"], .01)
        path = read_rows("limit")
        for k in ("ms_as", "lbu_bch"):
            z = np.array([r[k+"_fine_z"] for r in path])
            self.assertTrue(np.all(np.diff(z) > 0))
            self.assertLess(abs(limiting_radius()/z[-1]-1), .0045)
            self.assertLess(max(r[k+"_mesh_pct"] for r in path), .029)
            self.assertEqual(sum(r[k+"_reference_z"] is not None for r in path), 4)


if __name__ == "__main__":
    unittest.main()
