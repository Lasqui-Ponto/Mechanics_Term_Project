"""Small dimensional checks only; neither production scan runs in CI."""

from dataclasses import replace
import copy
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.constants import G,c

from Thin_Shell_Study.physical_model import (
    Chamber, PhysicalParameters, HBARC_EV_M, MPL_EV, KG_M3_TO_EV4,
    fitted_inverse_square_residual,published_lab_prediction,response_charge,
    solar_differential_prediction,solve_chamber,
)


class PhysicalStudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs=json.loads((Path(__file__).resolve().parents[1]/"Thin_Shell_Study/physical_inputs.json").read_text(encoding="utf-8"))

    def test_si_natural_units_and_gravity_normalization(self):
        self.assertAlmostEqual(HBARC_EV_M/1.973269804e-7,1,places=8)
        self.assertAlmostEqual(KG_M3_TO_EV4/4.31013e15,1,places=6)
        # A point source in a massless linear scalar field must give 2 beta^2 aN.
        p=PhysicalParameters(beta=3)
        mass,radius=2.,.1
        mass_ev=mass*c**2/1.602176634e-19
        r_natural=radius/HBARC_EV_M
        gradient_ev_m=(mass_ev/(4*np.pi*p.coupling_ev*r_natural**2))/HBARC_EV_M
        ratio=abs(p.acceleration_m_s2(gradient_ev_m))/(G*mass/radius**2)
        self.assertAlmostEqual(ratio,2*p.beta**2,places=11)

    def test_uniform_density_constant_field_is_exact(self):
        a=Chamber(source_density_kg_m3=1,wall_density_kg_m3=1,vacuum_density_kg_m3=1)
        p=PhysicalParameters()
        s=solve_chamber(p,a,cells_per_region=80)
        self.assertEqual(len(s.field_ev),4*80)
        self.assertTrue(np.all(np.diff(s.faces_m)>0))
        np.testing.assert_allclose(s.field_ev,p.equilibrium_ev(1),rtol=2e-9)

    def test_published_spherical_benchmark_without_calibration(self):
        a=Chamber(source_radius_m=.01,chamber_radius_m=.05)
        p=PhysicalParameters(.0001,1000)
        s=solve_chamber(p,a,cells_per_region=320)
        self.assertLess(abs(-s.acceleration(a.near_m)/5e-10-1),.04)
        empty=solve_chamber(p,replace(a,source_radius_m=0),cells_per_region=320)
        xi=empty.field_ev[0]/(2*p.lambda_ev**5*(a.chamber_radius_m/HBARC_EV_M)**2)**(1/3)
        self.assertAlmostEqual(xi,.55,delta=.004)

    def test_force_mesh_refinement(self):
        a,p=Chamber(),PhysicalParameters()
        coarse=solve_chamber(p,a,cells_per_region=240)
        fine=solve_chamber(p,a,cells_per_region=480)
        self.assertLess(abs(coarse.acceleration(a.near_m)/fine.acceleration(a.near_m)-1),.004)
        self.assertLess(fine.relative_residual,1e-8)

    def test_exterior_air_domain_does_not_set_interior_signal(self):
        a,p=Chamber(),PhysicalParameters()
        base=solve_chamber(p,a,cells_per_region=240)
        larger=solve_chamber(p,replace(a,air_padding_m=.04),cells_per_region=240)
        self.assertLess(abs(base.acceleration(a.near_m)/larger.acceleration(a.near_m)-1),1e-6)

    def test_saved_physical_results_match_numerical_source(self):
        study=Path(__file__).resolve().parents[1]/'Thin_Shell_Study'
        metrics=json.loads((study/'results/physical/physical_metrics.json').read_text(encoding='utf-8'))
        for name,digest in metrics['source_sha256'].items():
            self.assertEqual(hashlib.sha256((study/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest(),digest,
                             f'{name} changed: regenerate physical results explicitly')
        self.assertFalse(metrics['numerical']['original_725_scan_rerun'])
        self.assertFalse(metrics['benchmarks']['calibration_used'])
        self.assertLess(metrics['audit']['max_acceleration_relative_change'],.005)

    def test_probe_response_is_computed_not_assigned(self):
        p=PhysicalParameters()
        q,raw=response_charge(p,.1,np.array([1e-6,1e-4,1e-3]),2200)
        self.assertEqual(q[0],1.)
        self.assertGreater(q[1],q[2])
        self.assertAlmostEqual(raw[1]/raw[2],100.,places=9)

    def test_published_limit_and_scaling_are_explicit(self):
        reference=self.inputs['elder2016']
        options=dict(coefficient=reference['acceleration_per_beta_m_s2'],
                     reference_lambda_ev=reference['lambda_ev'])
        self.assertAlmostEqual(published_lab_prediction(PhysicalParameters(.0024,1e4),**options)/1.2e-6,1)
        self.assertAlmostEqual(published_lab_prediction(PhysicalParameters(.0048,1e4),**options)/1.2e-6,2**(5/3))
        # Preserve the published upper limit; do not silently substitute 1%.
        self.assertEqual(self.inputs['measurement']['attractive_acceleration_upper_95_m_s2'],5.5e-6)

    def test_nondefault_published_normalization_and_reference_scale(self):
        p=PhysicalParameters(.0024,1e4)
        base=published_lab_prediction(p,coefficient=1.2e-10,reference_lambda_ev=.0024)
        changed=published_lab_prediction(p,coefficient=2.4e-10,reference_lambda_ev=.0048)
        self.assertAlmostEqual(changed/base,2*2**(-5/3))
        upper=self.inputs['measurement']['attractive_acceleration_upper_95_m_s2']
        per_beta=published_lab_prediction(replace(p,beta=1),coefficient=2.4e-10,reference_lambda_ev=.0048)
        crossing=replace(p,beta=upper/per_beta)
        self.assertAlmostEqual(published_lab_prediction(crossing,coefficient=2.4e-10,reference_lambda_ev=.0048)/upper,1)
        with self.assertRaises(TypeError):
            published_lab_prediction(p)  # prevent fallback to an unconfigured normalization

    def test_run_passes_json_normalization_to_the_prediction(self):
        from Thin_Shell_Study import run_physical_study as runner
        changed=copy.deepcopy(self.inputs)
        changed['elder2016']['lambda_ev']=.0036
        changed['elder2016']['acceleration_per_beta_m_s2']=2.4e-10

        class PredictionReached(Exception):
            pass

        with tempfile.TemporaryDirectory() as temporary:
            directory=Path(temporary)
            (directory/'physical_inputs.json').write_text(json.dumps(changed),encoding='utf-8')
            # Stop at the first prediction: a few benchmark solves, no scan or figures.
            with patch.object(runner,'HERE',directory), patch.object(runner,'OUT',directory/'results'), \
                    patch.object(runner,'published_lab_prediction',side_effect=PredictionReached) as prediction:
                with self.assertRaises(PredictionReached):
                    runner.run(cells=160)
            prediction.assert_called_once_with(PhysicalParameters(.0036,1000),
                coefficient=2.4e-10,reference_lambda_ev=.0036)

    def test_solar_plot_uses_configured_uncertainty_for_colors_contours_and_label(self):
        from Thin_Shell_Study import physical_figures as figures
        from matplotlib.figure import Figure
        source=Path(__file__).resolve().parents[1]/'Thin_Shell_Study/results/physical'
        captured={}

        def inspect_figure(figure,path,*args,**kwargs):
            if Path(path).stem=='solar_observability':
                captured['colors']=np.ma.array(figure.axes[0].collections[0].get_array(),copy=True)
                captured['label']=figure.axes[1].get_ylabel()

        with tempfile.TemporaryDirectory() as temporary:
            directory=Path(temporary)/'results/physical'
            shutil.copytree(source,directory)
            metrics=json.loads((directory/'physical_metrics.json').read_text(encoding='utf-8'))
            metrics['inputs']['solar']['llr_quoted_uncertainty']=2.6e-13
            (directory/'physical_metrics.json').write_text(json.dumps(metrics),encoding='utf-8')
            with patch.object(Figure,'savefig',new=inspect_figure), \
                    patch.object(figures,'contour') as contours:
                figures.render(directory)
            solar=figures.table(directory/'solar_diagnostic.csv')
            mask=~figures.boolean_grid(solar,'long_range_screened')
            _,_,eta=figures.grid(solar,'eta')
            expected=np.ma.masked_where(mask,np.log10(np.maximum(np.abs(eta)/2.6e-13,1e-99)))
            np.testing.assert_allclose(captured['colors'].compressed(),expected.compressed())
            np.testing.assert_array_equal(np.ma.getmaskarray(captured['colors']),mask)
            self.assertIn(r'2.6\times10^{-13}',captured['label'])
            for call,key in zip(contours.call_args_list[-3:],('eta','eta_low_density','eta_high_density')):
                _,_,eta=figures.grid(solar,key)
                expected=np.ma.masked_where(mask,np.abs(eta)/2.6e-13)
                np.testing.assert_allclose(call.args[3].compressed(),expected.compressed())
                self.assertEqual(call.args[4],1)

    def test_fitted_gm_absorbs_inverse_square_signal(self):
        r=np.linspace(.5,3,90)
        residual,_=fitted_inverse_square_residual(r,2.7/r**2)
        self.assertLess(np.max(np.abs(residual)),1e-13)
        finite,_=fitted_inverse_square_residual(r,2.7/r**2*(1+r)*np.exp(-r))
        self.assertGreater(np.max(np.abs(finite)),.01)

    def test_solar_observable_is_differential_and_not_alpha(self):
        result=solar_differential_prediction(PhysicalParameters(.0024,1),self.inputs['solar'])
        self.assertLess(result['eta'],0)
        self.assertLess(result['charges']['sun'],result['charges']['earth'])
        self.assertLess(result['charges']['earth'],result['charges']['moon'])
        self.assertTrue(result['long_range_screened'])
        self.assertNotIn('excluded',result)

    def test_invalid_physical_inputs_fail(self):
        for lam,beta in [(0,1),(1,-1),(np.nan,1)]:
            with self.assertRaises(ValueError): PhysicalParameters(lam,beta)
        with self.assertRaises(ValueError): Chamber(source_radius_m=1)
        for coefficient,reference_lambda in [(0,.0024),(np.nan,.0024),(1.2e-10,-1),(1.2e-10,np.inf)]:
            with self.assertRaises(ValueError):
                published_lab_prediction(PhysicalParameters(),coefficient=coefficient,
                                         reference_lambda_ev=reference_lambda)


if __name__ == '__main__':
    unittest.main()
