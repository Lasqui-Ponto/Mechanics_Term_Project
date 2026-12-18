"""Axisymmetric chameleon field outside a centred, solid sphere.

Use the upper meridian (s,z) with s the cylindrical radius. Structured Q1
elements follow rays from the source to the wall. Natural conditions at
the axis and equator implement symmetry. Only gas is meshed: the screened
metal surfaces have prescribed field values, unlike the four-region FVM.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve

from .physical_model import Chamber, HBARC_EV_M, KG_M3_TO_EV4, PhysicalParameters


@dataclass
class Meridian:
    # Dimensionless node coordinates in units of the chamber radius.
    s: np.ndarray
    z: np.ndarray
    stiffness: object
    volume: np.ndarray
    free: np.ndarray
    scale_m: float
    source_radius_m: float


def make_mesh(chamber: Chamber, n: int, height_m: float | None = None) -> Meridian:
    """n radial by n/2 angular elements; height=None selects a sphere."""
    if not isinstance(n, int) or n < 16 or n % 4:
        raise ValueError("n must be a multiple of four >= 16")
    radius, source = chamber.chamber_radius_m, chamber.source_radius_m
    if not 0 < source < radius:
        raise ValueError("a positive source must fit in the chamber")
    if height_m is None:
        theta = np.linspace(0, np.pi / 2, n // 2 + 1)
        outer = np.ones_like(theta)
    else:
        if not np.isfinite(height_m) or height_m <= 2 * source:
            raise ValueError("the source must fit between the endcaps")
        half = height_m / (2 * radius)
        corner = np.arctan(half)
        # A ray goes exactly through the corner; no element cuts across it.
        theta = np.r_[np.linspace(0, corner, n // 4 + 1),
                      np.linspace(corner, np.pi / 2, n // 4 + 1)[1:]]
        outer = 1 / np.maximum(np.cos(theta), np.sin(theta) / half)
    t = np.linspace(0, 1, n + 1)
    # Cubic grading resolves the steep field near each screened surface.
    t = t**3 / (t**3 + (1 - t)**3)
    radial = source / radius + np.outer(t, outer - source / radius)
    s, z = radial * np.cos(theta), radial * np.sin(theta)
    s[:, -1] = 0.
    nodes = np.arange(s.size).reshape(s.shape)
    cells = np.stack([corner.ravel() for corner in (
        nodes[:-1, :-1], nodes[1:, :-1], nodes[1:, 1:], nodes[:-1, 1:])], axis=1)
    stiffness, volume = _assemble(s.ravel()[cells], z.ravel()[cells], cells, s.size)
    return Meridian(s, z, stiffness, volume, nodes[1:-1].ravel(), radius, source)


def _assemble(s, z, cells, count):
    """Integrate s grad(N_i).grad(N_j) and lump s N_i by 2x2 Gauss quadrature.

    The common factor 2*pi from azimuthal integration cancels.
    """
    local_k = np.zeros((len(cells), 4, 4))
    mass = np.zeros_like(s)
    signs_u = np.array([-1., 1., 1., -1.])
    signs_v = np.array([-1., -1., 1., 1.])
    gauss = np.array([-1., 1.]) / np.sqrt(3)
    for u in gauss:
        for v in gauss:
            shape = (1 + u * signs_u) * (1 + v * signs_v) / 4
            du = signs_u * (1 + v * signs_v) / 4
            dv = signs_v * (1 + u * signs_u) / 4
            su, sv = s @ du, s @ dv
            zu, zv = z @ du, z @ dv
            det = su * zv - sv * zu
            if np.any(det <= 0):
                raise ValueError("invalid element orientation")
            ds = (zv[:, None] * du - zu[:, None] * dv) / det[:, None]
            dz = (su[:, None] * dv - sv[:, None] * du) / det[:, None]
            weight = (s @ shape) * det
            mass += weight[:, None] * shape
            local_k += weight[:, None, None] * (
                ds[:, :, None] * ds[:, None, :] + dz[:, :, None] * dz[:, None, :])
    indices = np.broadcast_arrays(cells[:, :, None], cells[:, None, :])
    matrix = coo_matrix((local_k.ravel(), tuple(i.ravel() for i in indices)),
                        shape=(count, count)).tocsr()
    return matrix, np.bincount(cells.ravel(), weights=mass.ravel(), minlength=count)


@dataclass
class MeridianSolution:
    mesh: Meridian
    parameters: PhysicalParameters
    field_ev: np.ndarray
    iterations: int
    residual: float

    def inward(self, s_m):
        """Positive toward the source. Differentiate the equatorial trace."""
        s = np.asarray(s_m, dtype=float)
        x = self.mesh.s[:, 0] * self.mesh.scale_m
        if not np.all(np.isfinite(s) & (s > x[0]) & (s < x[-1])):
            raise ValueError("evaluate in the equatorial gas gap")
        trace = CubicSpline(x, self.field_ev[:, 0], extrapolate=False)
        return -self.parameters.acceleration_m_s2(trace(s, 1))


def solve_meridian(mesh: Meridian, p: PhysicalParameters, chamber: Chamber, *,
                   boundary_factor=1., tolerance=1e-9, max_iterations=50):
    """Damped Newton solve of K u + V (eta - u^-2) = 0 at free nodes."""
    if (mesh.scale_m != chamber.chamber_radius_m or
            mesh.source_radius_m != chamber.source_radius_m):
        raise ValueError("geometry mismatch")
    if not np.isfinite(boundary_factor) or boundary_factor <= 0:
        raise ValueError("boundary_factor must be finite and positive")
    length = mesh.scale_m / HBARC_EV_M
    scale = (p.lambda_ev**5 * length**2)**(1 / 3)
    eta = chamber.vacuum_density_kg_m3 * KG_M3_TO_EV4 * length**2 / (p.coupling_ev * scale)
    inner = boundary_factor * p.equilibrium_ev(chamber.source_density_kg_m3) / scale
    outer = boundary_factor * p.equilibrium_ev(chamber.wall_density_kg_m3) / scale
    radius = np.hypot(mesh.s, mesh.z)
    gap = radius[-1] - radius[0]
    t = (radius - radius[0]) / gap
    u = (inner * (1 - t) + outer * t + (2 * gap * t * (1 - t))**(2 / 3)).ravel()
    free = mesh.free
    k = mesh.stiffness[free]
    kff = k[:, free].tocsc()
    mass = mesh.volume[free]
    for step in range(1, max_iterations + 1):
        v = u[free]
        residual = k @ u + mass * (eta - v**-2)
        correction = spsolve(kff + diags(2 * mass / v**3, format="csc"), -residual)
        if not np.isfinite(correction).all():
            raise RuntimeError("nonfinite Newton correction")
        relative = correction / v
        u[free] += correction / max(1., -relative.min() / 0.8)
        if np.max(np.abs(relative)) < tolerance:
            break
    else:
        raise RuntimeError("meridian Newton iteration did not converge")
    v = u[free]
    norm = np.max(np.abs(k @ u + mass * (eta - v**-2)) /
                  (kff.diagonal() * v + mass * (eta + v**-2)))
    if not np.isfinite(norm) or norm > 1e-8 or np.min(u) <= 0:
        raise RuntimeError("invalid converged meridian solution")
    return MeridianSolution(mesh, p, u.reshape(mesh.s.shape) * scale, step, float(norm))
