"""Resolve threshold crossings and compare matched, centred cavity geometries.

Run after run_physical_study. This separate audit never calls the 725-point
scan. The laboratory grid supplies brackets only; the field is solved again
at every trial coupling, including at the returned roots.
"""
from __future__ import annotations

import csv
from functools import lru_cache
import hashlib
from itertools import groupby
import json
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.optimize import brentq

from .axisymmetric import make_mesh, solve_meridian
from .physical_model import Chamber, PhysicalParameters, solve_chamber
from .run_physical_study import laboratory_solver, write_csv

HERE = Path(__file__).resolve().parent
OUT = HERE / "results" / "observability"
BASE = HERE / "results" / "physical"
INPUTS = ("physical_model.py", "physical_inputs.json", "axisymmetric.py",
          "run_physical_study.py", "run_observability.py", "results/physical/lab_projection.csv")


def fingerprint(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def crossing_bracket(rows, key, upper):
    """Require a single bracket, not an extrapolation from a grid edge."""
    beta = np.array([float(row["beta"]) for row in rows])
    values = np.array([float(row[key]) for row in rows])
    if (not np.all(np.isfinite(values)) or not np.all(np.diff(beta) > 0)
            or not np.all(np.diff(values) > 0)):
        raise ValueError("ordered, strictly increasing scan required")
    i = int(np.searchsorted(values, upper))
    if upper < values[0] or upper > values[-1]:
        return None
    i = max(i, 1)
    return beta[i-1], beta[i]


def refine_slice(lam, rows, upper, solver, cells):
    """Compare roots only when both pass the original applicability tests."""
    @lru_cache(maxsize=64)
    def trial(beta):
        return solver(PhysicalParameters(lam, float(beta)), cells)[2]

    result = dict(lambda_ev=lam, cells=cells)
    for kind in ("sphere", "thin"):
        key = f"a_{kind}_m_s2"
        bracket = crossing_bracket(rows, key, upper)
        if bracket is None:
            raise ValueError(f"no {kind} crossing on the saved grid at {lam:g} eV")
        lo, hi = bracket
        root = brentq(lambda b: trial(b)[key] / upper - 1, lo, hi, rtol=1e-9)
        row = trial(root)
        result[f"beta_{kind}"] = root
        result[f"{kind}_passes"] = bool(row["scaling_checks_pass"])
        result[f"{kind}_relative_residual"] = abs(row[key] / upper - 1)
    valid = result["sphere_passes"] and result["thin_passes"]
    result["both_pass"] = valid
    result["shift_percent"] = 100 * (result["beta_thin"] / result["beta_sphere"] - 1) if valid else None
    result["bias_over_u_at_sphere"] = (trial(result["beta_sphere"])[
        "approximation_bias_over_reported_uncertainty"] if valid else None)
    return result


def resolve_boundaries(inputs, cells):
    upper = inputs["measurement"]["attractive_acceleration_upper_95_m_s2"]
    solver = laboratory_solver(inputs, cells)
    with (BASE / "lab_projection.csv").open(encoding="utf-8") as stream:
        grid = list(csv.DictReader(stream))
    rows = []
    for lam, group in groupby(grid, key=lambda row: float(row["lambda_ev"])):
        points = list(group)
        base = refine_slice(lam, points, upper, solver, cells)
        fine = refine_slice(lam, points, upper, solver, 2 * cells)
        rows.extend([base, fine])
    return rows


def geometry_record(solution, chamber, height, factor):
    """Use the first bracketed change from inward to outward in the gas."""
    x = np.linspace(chamber.source_radius_m + .001, chamber.chamber_radius_m - .001, 301)
    a = solution.inward(x)
    crossings = np.flatnonzero((a[:-1] > 0) & (a[1:] <= 0))
    if len(crossings) != 1:
        raise RuntimeError("expected one inward-to-outward crossing")
    i = crossings[0]
    zero = brentq(solution.inward, x[i], x[i+1], xtol=1e-12)
    return dict(shape="sphere" if height is None else "cylinder",
                height_m=height, n_radial=solution.mesh.s.shape[0]-1,
                n_angular=solution.mesh.s.shape[1]-1, boundary_factor=factor,
                lambda_ev=solution.parameters.lambda_ev, beta=solution.parameters.beta,
                near_m=chamber.near_m, inward_near_m_s2=float(solution.inward(chamber.near_m)),
                zero_radius_m=zero, inward_at_30mm_m_s2=float(solution.inward(.030)),
                newton_iterations=solution.iterations, scaled_residual=solution.residual)


def compare_shapes(inputs, p, cells):
    chamber = Chamber(**inputs["lab"])
    height = inputs["elder2016"]["cylinder_height_m"]
    records, profiles = [], {}
    levels = (64, 128, 256)
    radii = np.unique(np.r_[np.linspace(.012, .050, 381), chamber.near_m])
    for n in levels:
        for h in (None, height):
            mesh = make_mesh(chamber, n, h)
            field = solve_meridian(mesh, p, chamber)
            row = geometry_record(field, chamber, h, 1.)
            records.append(row)
            print(n, row["shape"], row["inward_near_m_s2"], flush=True)
            if n == levels[-1]:
                profiles[row["shape"]] = field.inward(radii)
            if n == levels[-2]:
                stress = solve_meridian(mesh, p, chamber, boundary_factor=2.)
                records.append(geometry_record(stress, chamber, h, 2.))
    # A shape-only sweep, not a set of experimental configurations.
    for h in (.05, .06, .09, .122, .15):
        field = solve_meridian(make_mesh(chamber, levels[-2], h), p, chamber)
        records.append(geometry_record(field, chamber, h, 1.))
    profile = [dict(radius_m=r, sphere_inward_m_s2=a, cylinder_inward_m_s2=b)
               for r, a, b in zip(radii, profiles["sphere"], profiles["cylinder"])]
    sphere, cylinder = [[row for row in records if row["height_m"] == h
                         and row["boundary_factor"] == 1.] for h in (None, height)]
    def excess(s, c):
        return 100 * (s["inward_near_m_s2"] / c["inward_near_m_s2"] - 1)

    value = excess(sphere[-1], cylinder[-1])
    coarse = excess(sphere[-2], cylinder[-2])
    stress = excess(*(row for row in records if row["boundary_factor"] == 2.))
    fvm = -float(solve_chamber(p, chamber, cells_per_region=2*cells).acceleration(chamber.near_m))
    ref = 100 * inputs["elder2016"]["centered_sphere_excess_over_cylinder"]
    metrics = dict(n_radial=levels[-1], n_angular=levels[-1]//2,
                   height_m=height, beta=p.beta, lambda_ev=p.lambda_ev,
                   near_m=chamber.near_m, fvm_cells_per_region=2*cells, fvm_near_m_s2=fvm,
                   sphere=sphere[-1], cylinder=cylinder[-1], sphere_excess_percent=value,
                   published_excess_percent=ref, difference_pp=value-ref,
                   max_refinement_percent=max(
                       abs(rows[-2]["inward_near_m_s2"] / rows[-1]["inward_near_m_s2"] - 1) * 100
                       for rows in (sphere, cylinder)),
                   refinement_change_pp=abs(value-coarse),
                   doubled_surface_change_pp=abs(stress-coarse),
                   sphere_fem_vs_fvm_percent=100 * (sphere[-1]["inward_near_m_s2"] / fvm - 1),
                   zero_shift_mm=1000 * (cylinder[-1]["zero_radius_m"] - sphere[-1]["zero_radius_m"]))
    return records, profile, metrics


def summarize_boundaries(rows, cells, ref_lambda):
    original = {r["lambda_ev"]: r for r in rows if r["cells"] == cells}
    refined = {r["lambda_ev"]: r for r in rows if r["cells"] == 2*cells}
    if original.keys() != refined.keys() or len(rows) != 2*len(original):
        raise ValueError("Expected one coarse and one refined result per Lambda")
    pairs = [(a, refined[lam]) for lam, a in original.items()
             if a["both_pass"] and refined[lam]["both_pass"]]
    checked = [a for a, b in pairs]
    shifts = [r["shift_percent"] for r in checked]
    biases = [r["bias_over_u_at_sphere"] for r in checked]
    fid = next(r for r in checked if r["lambda_ev"] == ref_lambda)
    return dict(slices=len(original), checked=len(checked), cells=cells,
                lambda_min_ev=min(r["lambda_ev"] for r in checked),
                lambda_max_ev=max(r["lambda_ev"] for r in checked),
                shift_min_percent=min(shifts), shift_max_percent=max(shifts),
                bias_min=min(biases), bias_max=max(biases),
                fiducial_shift_percent=fid["shift_percent"],
                refined_fiducial_shift_percent=refined[ref_lambda]["shift_percent"],
                max_refinement_pp=max(abs(a["shift_percent"]-b["shift_percent"]) for a,b in pairs),
                max_root_residual=max(r[key] for r in rows for key in
                                      ("sphere_relative_residual", "thin_relative_residual")))


def run():
    inputs = json.loads((HERE / "physical_inputs.json").read_text(encoding="utf-8"))
    base = json.loads((BASE / "physical_metrics.json").read_text(encoding="utf-8"))
    if base["inputs"] != inputs or any(fingerprint(HERE / k) != v
                                      for k,v in base["source_sha256"].items()):
        raise RuntimeError("refresh the physical study before resolving its boundaries")
    cells = base["numerical"]["cells_per_region"]
    p = PhysicalParameters(base["fiducial"]["lambda_ev"], base["fiducial"]["beta"])
    records, profile, geometry = compare_shapes(inputs, p, cells)
    boundaries = resolve_boundaries(inputs, cells)
    results = dict(schema=1, python=platform.python_version(), numpy=np.__version__,
                   scipy=scipy.__version__, source_sha256={k:fingerprint(HERE/k) for k in INPUTS},
                   geometry=geometry, boundaries=summarize_boundaries(boundaries, cells, p.lambda_ev))
    OUT.mkdir(exist_ok=True, parents=True)
    write_csv(OUT / "threshold_roots.csv", boundaries)
    write_csv(OUT / "geometry_audit.csv", records)
    write_csv(OUT / "equatorial_profiles.csv", profile)
    (OUT / "metrics.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n",
                                      encoding="utf-8")
    print(json.dumps(results, indent=2), flush=True)
    from .observability_figures import render
    render(OUT)


if __name__ == "__main__":
    run()
