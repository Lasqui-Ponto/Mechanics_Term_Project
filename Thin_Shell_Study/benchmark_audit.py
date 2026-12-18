"""Uncalibrated controls for Elder et al. (2016), Sec. 5.1, Case 3.

All accelerations are positive toward the source. The Cartesian experiment
tests one possible discretization, not the unpublished mesh of that paper.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import cg

from .axisymmetric import make_mesh, solve_meridian
from .physical_model import HBARC_EV_M, KG_M3_TO_EV4, solve_chamber


def refinement(p, chamber, published, base=480):
    """Resolve both wall models on identical grids inside the cavity."""
    rows = []
    for n in (base//4, base//2, base, 2*base, 4*base, 8*base):
        full, fixed = [solve_chamber(p, chamber, cells_per_region=n, fixed_inner_wall=wall)
                       for wall in (False, True)]
        value = -float(full.acceleration(chamber.near_m))
        steel = -float(fixed.acceleration(chamber.near_m))
        change = abs(rows[-1]["acceleration_m_s2"]/value-1) if rows else None
        rows.append(dict(cells_per_region=n, acceleration_m_s2=value,
                         fixed_steel_m_s2=steel, wall_shift=steel/value-1,
                         difference_from_published=value/published-1,
                         refinement_change=change))
    return rows, full

def cartesian_stencil(k, source_ratio):
    """Six face-neighbors on a cubic lattice, reduced by exact octahedral symmetry.

    Unknown gas sites satisfy r_source < |x| < r_wall. Metal sites, including
    boundary nodes, take their respective equilibrium fields. Orbit counts
    symmetrize the reduced Dirichlet Laplacian for conjugate gradients.
    """
    if not isinstance(k, int) or k < 12 or not 0 < source_ratio < 1:
        raise ValueError("expected at least 12 intervals and a source inside the wall")
    # 0 <= z <= y <= x <= k. Sorted triples have unique lexicographic indices.
    i, j = np.tril_indices(k+1)
    x, y = np.repeat((i, j), j+1, axis=1)
    z = np.arange(len(x))-np.repeat(np.cumsum(j+1)-(j+1), j+1)
    radius2 = x*x+y*y+z*z
    # A mathematically integral squared radius may round just below an integer.
    cut = int(np.floor((source_ratio*k)**2 + 1.e-10))
    gas = (radius2 > cut) & (radius2 < k*k)
    points = np.column_stack((x[gas], y[gas], z[gas]))
    count = len(points)
    if not count:
        raise ValueError("no gas nodes")

    def key(t):
        return (t[:, 0]*(k+1)+t[:, 1])*(k+1)+t[:, 2]

    keys = key(points)
    inner = np.zeros(count)
    outer = np.zeros(count)
    edges = []
    for direction in np.vstack((np.eye(3, dtype=int), -np.eye(3, dtype=int))):
        t = np.sort(np.abs(points+direction), axis=1)[:, ::-1]
        d = (t*t).sum(axis=1)
        inner += d <= cut
        outer += d >= k*k
        free = (d > cut) & (d < k*k)
        edges.append((np.flatnonzero(free), np.searchsorted(keys, key(t[free]))))
    permutations = np.where(points[:, 0] == points[:, 2], 1,
                            np.where((points[:, 0] == points[:, 1]) |
                                     (points[:, 1] == points[:, 2]), 3, 6))
    weights = permutations * 2**(points > 0).sum(axis=1)
    rows, cols = np.concatenate(edges, axis=1)
    links = coo_matrix((weights[rows], (rows, cols)), shape=(count, count)).tocsr()
    lap = diags(6.*weights, format="csr")-links
    if (lap-lap.T).nnz:
        raise ArithmeticError("inconsistent cubic symmetry reduction")
    return points, weights, lap, inner, outer

def cartesian_gas(p, chamber, k):
    """Solve the nonlinear difference equations by Newton, not a fitted profile."""
    radius = chamber.chamber_radius_m
    length = radius/HBARC_EV_M
    scale = (p.lambda_ev**5 * length**2)**(1/3)
    eta = chamber.vacuum_density_kg_m3*KG_M3_TO_EV4*length**2/(p.coupling_ev*scale)
    ratio = chamber.source_radius_m/radius
    sites, w, lap, inner, outer = cartesian_stencil(k, ratio)
    rhs = (inner*p.equilibrium_ev(chamber.source_density_kg_m3)/scale
           + outer*p.equilibrium_ev(chamber.wall_density_kg_m3)/scale - eta/k**2)
    fraction = (np.linalg.norm(sites, axis=1)/k-ratio)/(1-ratio)
    u = .5*(4*np.maximum(fraction*(1-fraction), .1/k))**(2/3)
    for _ in range(30):
        res = lap@u-w*(rhs+1/(k*u)**2)
        jac = lap+diags(2*w/(k*k*u**3))
        step, code = cg(jac, -res, rtol=1.e-8, maxiter=1500,
                        M=diags(1/jac.diagonal(), format="csr"))
        if code or not np.isfinite(step).all():
            raise ArithmeticError(f"linear solve failed: {code}")
        relative = step/u
        u += step*min(1., .8/max(1.e-8, -relative.min()))
        if np.max(np.abs(relative)) < 1.e-9:
            break
    else:
        raise ArithmeticError("Cartesian Newton solve did not converge")
    axis = sites[:, 1] == 0
    field = CubicSpline(sites[axis, 0]*radius/k, u[axis]*scale, extrapolate=False)
    inward = -float(p.acceleration_m_s2(field(chamber.near_m, 1)))
    residual = np.max(np.abs((lap@u)/w-rhs-1/(k*u)**2))
    if not np.isfinite(inward) or not residual < 1.e-9:
        raise ArithmeticError("invalid location or unresolved lattice")
    return dict(steps_per_radius=k, spacing_mm=1.e3*radius/k, unknowns=len(u),
                gas_sites=int(w.sum()), acceleration_m_s2=inward,
                max_stencil_residual=float(residual))


def audit_benchmark(p, chamber, published, cells):
    """One change at a time; the printed acceleration is for comparison only."""
    mesh, finest_sol = refinement(p, chamber, published, cells)
    fine = mesh[-1]["acceleration_m_s2"]
    # A position sensitivity at the printed distance, not a fitted input.
    displacement = 0.05e-3
    def inward(r):
        return -float(finest_sol.acceleration(r))

    near = chamber.near_m
    # Invert on the local branch only. Leave an unbracketed value undefined.
    low, high = near-.001, near+.001
    target_shift = None
    if (inward(low)-published)*(inward(high)-published) < 0:
        root = brentq(lambda r: inward(r)-published, low, high, xtol=1.e-13)
        target_shift = 1.e6*(root-near)

    # Same prescribed metal surface values for both gas-only discretizations.
    meridian = []
    for n in (64, 128, 256):
        field = solve_meridian(make_mesh(chamber, n), p, chamber)
        meridian.append(dict(radial=n, angular=n//2,
                             acceleration_m_s2=float(field.inward(near)),
                             scaled_residual=field.residual))
    smooth = meridian[-1]["acceleration_m_s2"]
    cubic = []
    for k in (25, 50, 100, 200):
        row = cartesian_gas(p, chamber, k)
        row["relative_to_finest_meridian"] = row["acceleration_m_s2"]/smooth-1
        cubic.append(row)
    summary = dict(
        finest_cells=mesh[-1]["cells_per_region"],
        finest_acceleration_m_s2=fine, finest_difference=fine/published-1,
        baseline_to_finest=mesh[3]["acceleration_m_s2"]/fine-1,
        last_change=mesh[-1]["refinement_change"], wall_shift=mesh[-1]["wall_shift"],
        meridian_acceleration_m_s2=smooth, meridian_to_finest=smooth/fine-1,
        meridian_last_change=meridian[-2]["acceleration_m_s2"]/smooth-1,
        offset_m=displacement, closer_m_s2=inward(near-displacement),
        farther_m_s2=inward(near+displacement),
        position_shift_to_printed_um=target_shift,
        lattice_spacings_mm=[r["spacing_mm"] for r in cubic],
        lattice_accelerations_m_s2=[r["acceleration_m_s2"] for r in cubic],
        lattice_relative_to_meridian=[r["relative_to_finest_meridian"] for r in cubic],
        interpretation="Grid sensitivity experiment, not a reconstruction of the authors' mesh.")
    return summary, mesh, meridian, cubic
