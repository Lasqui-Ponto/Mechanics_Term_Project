"""Dimensional n=1 chameleon calculations, in SI and eV natural units.

The laboratory solver is a conservative spherical finite-volume Newton solve
through source, residual gas, steel wall and exterior air. It does not impose
a thin shell, a source charge, or phi=phi_min at an internal interface.
It is a spherical surrogate, not a simulation of an offset cylindrical vessel.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import G, c, elementary_charge, hbar
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve_banded


HBARC_EV_M = hbar * c / elementary_charge
MPL_EV = np.sqrt(hbar * c / (8.0 * np.pi * G)) * c**2 / elementary_charge
KG_M3_TO_EV4 = c**2 / elementary_charge * HBARC_EV_M**3


@dataclass(frozen=True)
class PhysicalParameters:
    lambda_ev: float = 2.4e-3
    beta: float = 1.0e3

    def __post_init__(self):
        if not np.isfinite(self.lambda_ev) or self.lambda_ev <= 0:
            raise ValueError("Lambda must be finite and positive")
        if not np.isfinite(self.beta) or self.beta <= 0:
            raise ValueError("beta must be finite and positive")

    @property
    def coupling_ev(self):
        return MPL_EV / self.beta

    def equilibrium_ev(self, density_kg_m3):
        density = np.asarray(density_kg_m3, dtype=float)
        if np.any(density <= 0):
            raise ValueError("equilibrium requires positive density")
        return np.sqrt(self.lambda_ev**5 * self.coupling_ev / (density * KG_M3_TO_EV4))

    def mass_ev(self, field_ev):
        field = np.asarray(field_ev, dtype=float)
        if np.any(field <= 0):
            raise ValueError("mass requires positive field")
        return np.sqrt(2.0 * self.lambda_ev**5 / field**3)

    def range_m(self, field_ev):
        return HBARC_EV_M / self.mass_ev(field_ev)

    def acceleration_m_s2(self, gradient_ev_m):
        return -c**2 / self.coupling_ev * np.asarray(gradient_ev_m)


@dataclass(frozen=True)
class Chamber:
    source_radius_m: float = 0.0095
    chamber_radius_m: float = 0.061
    wall_thickness_m: float = 0.02
    air_padding_m: float = 0.02
    source_density_kg_m3: float = 2700.0
    vacuum_density_kg_m3: float = 6.6e-14
    wall_density_kg_m3: float = 7000.0
    air_density_kg_m3: float = 1.0
    near_surface_m: float = 0.0088
    far_surface_m: float = 0.03

    def __post_init__(self):
        if not 0 <= self.source_radius_m < self.chamber_radius_m:
            raise ValueError("source must fit inside chamber")
        if min(self.wall_thickness_m, self.air_padding_m,
               self.source_density_kg_m3, self.vacuum_density_kg_m3,
               self.wall_density_kg_m3, self.air_density_kg_m3) <= 0:
            raise ValueError("dimensions and densities must be positive")

    @property
    def source_mass_kg(self):
        return 4 * np.pi / 3 * self.source_radius_m**3 * self.source_density_kg_m3

    @property
    def near_m(self):
        return self.source_radius_m + self.near_surface_m

    @property
    def far_m(self):
        return self.source_radius_m + self.far_surface_m


def _region_faces(left, right, minimum_step, cells):
    """Geometrically resolve both sides of every material interface."""
    half = (right - left) / 2
    minimum_step = max(min(minimum_step, half / 20), (right - left) * 1e-12)
    offsets = np.concatenate(([0.0], np.geomspace(minimum_step, half, cells // 2)))
    # Include the midpoint once by construction. np.unique is insufficient:
    # left+half and right-half can differ by one ulp and create a zero-volume
    # control cell after the r^3 subtraction.
    return np.concatenate((left + offsets, right - offsets[-2::-1]))


@dataclass
class ChamberSolution:
    parameters: PhysicalParameters
    chamber: Chamber
    radius_m: np.ndarray
    field_ev: np.ndarray
    faces_m: np.ndarray
    flux_ev_m: np.ndarray
    iterations: int
    relative_newton_step: float
    relative_residual: float

    def phi(self, radius_m):
        return PchipInterpolator(self.radius_m, self.field_ev, extrapolate=False)(radius_m)

    def gradient(self, radius_m):
        radius = np.asarray(radius_m, dtype=float)
        if np.any(radius <= 0) or np.any(radius >= self.faces_m[-1]):
            raise ValueError("gradient evaluation must be inside the positive-radius domain")
        return PchipInterpolator(self.faces_m, self.flux_ev_m, extrapolate=False)(radius) / radius**2

    def acceleration(self, radius_m):
        return self.parameters.acceleration_m_s2(self.gradient(radius_m))


def solve_chamber(parameters=PhysicalParameters(), chamber=Chamber(), *,
                  cells_per_region=240, tolerance=2e-10, max_iterations=180,
                  fixed_inner_wall=False):
    """Solve -div(grad(phi)) + rho/M - Lambda^5/phi^2 = 0.

    Unknowns are positive cell-centre field values. Newton's Jacobian is an
    M-matrix. A positivity line search handles strong density contrasts.
    Cell volumes integrate r^2 exactly; material interfaces are mesh faces.
    For the Elder Sec. 5.1 control only, fixed_inner_wall ends the domain at
    the cavity radius and imposes the steel minimum there. Keep the same
    mesh on the source and gas sides, including the wall-based length scale.
    """
    if cells_per_region < 30:
        raise ValueError("at least 30 cells per region are required")
    p, a = parameters, chamber
    scale_r = a.chamber_radius_m
    scale_phi = (p.lambda_ev**5 * (scale_r / HBARC_EV_M)**2)**(1 / 3)
    radii = [0.0, a.source_radius_m, a.chamber_radius_m,
             a.chamber_radius_m + a.wall_thickness_m,
             a.chamber_radius_m + a.wall_thickness_m + a.air_padding_m]
    densities = [a.source_density_kg_m3, a.vacuum_density_kg_m3,
                 a.wall_density_kg_m3, a.air_density_kg_m3]
    regions, rho = [], []
    for k, density in enumerate(densities):
        if fixed_inner_wall and k == 2:
            break
        lo, hi = radii[k:k + 2]
        if hi <= lo:
            continue
        neighbor_densities = densities[max(0, k-1):min(4, k+2)]
        shortest_range = min(float(p.range_m(p.equilibrium_ev(d))) for d in neighbor_densities)
        faces = _region_faces(lo, hi, min(shortest_range / 8, (hi-lo)*1e-5), cells_per_region)
        regions.append(faces if not regions else faces[1:])
        rho.extend([density] * (len(faces) - 1))
    faces_m = np.concatenate(regions)
    f = faces_m / scale_r
    x = (f[1:] + f[:-1]) / 2
    vol = (f[1:]**3 - f[:-1]**3) / 3
    eta = np.asarray(rho) * KG_M3_TO_EV4 * (scale_r / HBARC_EV_M)**2 / (p.coupling_ev * scale_phi)
    outer_density = a.wall_density_kg_m3 if fixed_inner_wall else a.air_density_kg_m3
    boundary = float(p.equilibrium_ev(outer_density) / scale_phi)
    conductance = f[1:-1]**2 / np.diff(x)
    outer = f[-1]**2 / (f[-1] - x[-1])
    diag = np.r_[conductance, outer] + np.r_[0.0, conductance]
    rhs = np.zeros_like(x)
    rhs[-1] = outer * boundary
    # Dense material starts at its local minimum; vacuum at chamber-scale phi.
    u = np.minimum(eta**-0.5, 0.7)
    vacuum = np.asarray(rho) == a.vacuum_density_kg_m3
    z = (x[vacuum] - a.source_radius_m / scale_r) / (1-a.source_radius_m / scale_r)
    if a.source_radius_m == 0:
        u[vacuum] *= np.maximum(1-z**2, 1e-10)**(2/3)
    else:
        u[vacuum] *= np.maximum(4*z*(1-z), 1e-10)**(2/3)
    u = np.maximum(u, np.minimum(eta**-0.5, 1e-6))

    def residual(values):
        out = diag * values - rhs + vol * (eta - values**-2)
        out[1:] -= conductance * values[:-1]
        out[:-1] -= conductance * values[1:]
        return out

    for iteration in range(max_iterations):
        res = residual(u)
        jac = np.zeros((3, len(x)))
        jac[0, 1:] = -conductance
        jac[1] = diag + 2 * vol / u**3
        jac[2, :-1] = -conductance
        step = solve_banded((1, 1), jac, -res, check_finite=False)
        relative_step = float(np.max(np.abs(step) / u))
        negative = step < 0
        damping = min(1.0, float(np.min(-0.85*u[negative] / step[negative]))) if np.any(negative) else 1.0
        u += damping * step
        if relative_step < tolerance:
            break
    else:
        raise RuntimeError(f"chamber Newton failed: step={relative_step:.3g}")
    res_scale = diag * u + rhs + vol * (eta + u**-2)
    relative_residual = float(np.max(np.abs(residual(u)) / res_scale))
    if relative_residual > 1e-8 or not np.all(np.isfinite(u)):
        raise RuntimeError(f"unresolved chamber residual {relative_residual:.3g}")
    flux = np.zeros(len(f))
    flux[1:-1] = conductance * np.diff(u)
    flux[-1] = outer * (boundary-u[-1])
    return ChamberSolution(p, a, x*scale_r, u*scale_phi, faces_m,
                           flux*scale_phi*scale_r, iteration+1,
                           relative_step, relative_residual)


def response_charge(parameters, ambient_field_ev, radius_m, density_kg_m3):
    """Leading uniform-sphere thin-shell response, not a two-body solution.

    Q=min[(phi_env-phi_body)/(2 beta M_Pl Phi_N),1], Phi_N=GM/(Rc^2).
    Used for a small bulk probe and as an atom unscreening consistency test.
    """
    radius = np.asarray(radius_m, dtype=float)
    density = np.asarray(density_kg_m3, dtype=float)
    if np.any(radius <= 0) or np.any(density <= 0):
        raise ValueError("probe radius and density must be positive")
    potential = 4*np.pi*G*density*radius**2/(3*c**2)
    raw = np.maximum(np.asarray(ambient_field_ev)-parameters.equilibrium_ev(density), 0) / (
        2*parameters.beta*MPL_EV*potential)
    return np.minimum(raw, 1.0), raw


def thin_shell_acceleration(parameters, chamber, background_ev, radius_m):
    charge, _ = response_charge(parameters, background_ev, chamber.source_radius_m,
                                chamber.source_density_kg_m3)
    r = np.asarray(radius_m)
    # This is explicitly the long-range thin-shell law, not a fitted Yukawa tail.
    return -2*parameters.beta**2*charge*G*chamber.source_mass_kg/r**2


def fitted_inverse_square_residual(radius_m, extra_acceleration, weights=None):
    """Project out a fitted GM from a signed radial acceleration signal."""
    radii = np.asarray(radius_m, dtype=float)
    signal = np.asarray(extra_acceleration, dtype=float)
    weight = np.ones_like(radii) if weights is None else np.asarray(weights, dtype=float)
    template = (radii[0]/radii)**2
    coefficient = np.sum(weight*template*signal)/np.sum(weight*template**2)
    return signal-coefficient*template, coefficient


def published_lab_prediction(parameters, *, coefficient, reference_lambda_ev):
    """Published apparatus normalization with conditional vacuum scaling.

    Both reference values must be supplied from the experiment input record.
    This is a literature-calibrated prediction, not an independent 3D solve.
    """
    if not np.isfinite(coefficient) or coefficient <= 0:
        raise ValueError("published acceleration coefficient must be finite and positive")
    if not np.isfinite(reference_lambda_ev) or reference_lambda_ev <= 0:
        raise ValueError("reference Lambda must be finite and positive")
    return coefficient*parameters.beta*(parameters.lambda_ev/reference_lambda_ev)**(5/3)


def solar_differential_prediction(parameters, inputs, *, density_factor=1.0):
    """Conditional leading thin-shell Earth-Moon differential solar response.

    Returns signed (a_E-a_M)/a_N with common Galactic phi, and diagnostics.
    No exclusion flag is produced: no multi-body field or ephemeris is fitted.
    """
    p = parameters
    rho_env = inputs["environment_density_kg_m3"]*density_factor
    bg = float(p.equilibrium_ev(rho_env))
    charges, raw, density_contrasts, interior_mr = {}, {}, {}, {}
    for body in ("sun", "earth", "moon"):
        r, gm = inputs[f"{body}_radius_m"], inputs[f"{body}_gm_m3_s2"]
        density = gm/G/(4*np.pi/3*r**3)
        q, q_raw = response_charge(p, bg, r, density)
        charges[body], raw[body] = float(q), float(q_raw)
        density_contrasts[body] = density/rho_env
        interior_mr[body] = float(r/p.range_m(p.equilibrium_ev(density)))
    au = inputs["au_m"]
    mr = float(au/p.range_m(bg))
    yukawa = (1+mr)*np.exp(-mr)
    eta = 2*p.beta**2*charges["sun"]*(charges["earth"]-charges["moon"])*yukawa
    # Warn where the uniform-background / point-monopole / long-range
    # interpretation is particularly weak. These are approximation cuts,
    # not experimental detection limits or proven global error bounds.
    surface_fraction = max(inputs[f"{b}_radius_m"]/float(p.range_m(bg)) for b in charges)
    return dict(eta=eta, charges=charges, raw_charges=raw,
                density_contrasts=density_contrasts, interior_mr=interior_mr,
                phi_environment_ev=bg, range_environment_m=float(p.range_m(bg)),
                m_au=mr, maximum_m_body_radius=surface_fraction,
                weak_coupling_ratio=bg/p.coupling_ev,
                long_range_screened=(mr < 0.1 and max(raw.values()) < 0.1
                                     and bg/p.coupling_ev < 1e-3))
