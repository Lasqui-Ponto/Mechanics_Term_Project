"""Single crossing in inverse-power models and two published sphere solutions.

The dimensionless field is u=phi/phi_bg; s is the exterior amplitude per
unit charge in the surface convention. No change to the archived n=1 solver.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

from .crossover import interior_root
from .thin_shell_model import ThinShellPoint


@dataclass(frozen=True)
class PowerSphere(ThinShellPoint):
    """V proportional to phi**(-n), linear matter coupling, constant exterior."""

    n: float = 1.

    def __post_init__(self):
        super().__post_init__()
        if not (np.isfinite([self.n, self.density_contrast, self.mu_out]).all() and self.n > 0):
            raise ValueError("need finite parameters and n > 0")

    @property
    def b_coefficient(self):
        return self.mu_out**2 / (self.n+1)

    @property
    def phi_core_ratio(self):
        return self.density_contrast**(-1/(self.n+1))

    @property
    def mu_in(self):
        return self.mu_out*self.density_contrast**((self.n+2)/(2*(self.n+1)))


def bch(point):
    """Burrage, Copeland & Hinds, arXiv:1408.1409 (A.15)-(A.16).

    Return S/R and Q in the surface convention. Only use the explicitly
    screened solution, with small mu and u_core checked by the caller.
    """
    if getattr(point, "n", 1.) != 1.:
        raise ValueError("BCH comparison restricted to n=1")
    ratio = 1 - 2/(3*point.charge_scale)
    if ratio < 0:
        raise ValueError("outside BCH strong-perturbation branch")
    core = np.sqrt(ratio)
    return core, np.exp(-point.mu_out)*(1-core**3)


def lbu(point):
    """Lévy, Bergé & Uzan, arXiv:2209.07226 (33)-(34) and following cubic."""
    mu = point.mu_out

    def cubic(t):
        return (point.epsilon + .5*t*t - (mu*t**3+1)/(3*(1+mu)) - 1/6)

    core = brentq(cubic, 0., 1., xtol=1.e-14) if cubic(0.) < 0 else 0.
    return core, (1-core**3)/(1+mu)


def bch_leading(point):
    """Sensitivity check: small-shell expression on the RHS of (A.19)."""
    bch(point)  # validate branch and n
    return np.exp(-point.mu_out)/point.charge_scale


def force_kernel(point, x):
    return 2*point.beta**2 * (1+point.mu_out*x) * np.exp(-point.mu_out*(x-1))


def error_crossing(point, direct_force, pair, left=1.02, right=20.):
    """Solve equality of absolute relative errors without using a midpoint."""
    high, low = pair
    if not high > low > 0:
        raise ValueError("need distinct positive charges in descending order")

    def difference(x):
        actual = float(direct_force(x))
        if actual <= 0 or not np.isfinite(actual):
            raise ArithmeticError("nonpositive or invalid force")
        ratio = force_kernel(point, x)/actual
        return abs(high*ratio-1) - abs(low*ratio-1)

    return interior_root(difference, left, right)


def power_profile(point: PowerSphere, tol=1.e-7, lengths=14., points=520, *, cutoff=None):
    """Collocate w=x(1-u) and w' on two intervals with a sharp density step.

    The unknowns are regular at zero. At the surface both components match.
    The exterior map stretches the grid logarithmically into the linear tail.
    Return (u, u') outside the source. A finite cutoff imposes u(cutoff)=1
    instead of the default far-field Robin approximation to free space.
    """
    delta, mu, n = point.density_contrast, point.mu_out, point.n
    end = max(40., lengths/mu) if cutoff is None else cutoff
    if not (np.isfinite(end) and end > 1. and lengths > 0 and tol > 0 and points >= 16):
        raise ValueError("invalid domain or collocation settings")
    rate = np.log(end)
    t = .5*(1-np.cos(np.linspace(0., np.pi, points)))
    c = 1-point.phi_core_ratio
    tail = c*np.exp(-mu*(np.exp(t*rate)-1))
    initial = np.array([c*t, np.full_like(t, c), tail, -mu*tail])

    def rhs(t, y):
        x = np.exp(rate*t)
        wi, di, wo, do = y
        ui = 1 - np.divide(wi, t, out=di.copy(), where=t != 0)
        uo = 1 - wo/x
        # Protect fractional powers during Newton line searches only.
        ri = np.maximum(ui, 1.e-10)**(-n-1) - delta
        ro = np.maximum(uo, 1.e-10)**(-n-1) - 1.
        return np.array([di, point.b_coefficient*t*ri, rate*x*do,
                         rate*x*x*point.b_coefficient*ro])

    def bc(a, b):
        outer = b[3]+mu*b[2] if cutoff is None else b[2]
        return np.array([a[0], b[0]-a[2], b[1]-a[3], outer])

    # Resolve the surface layer before requiring a small residual there.
    warm = solve_bvp(rhs, bc, t, initial, tol=max(tol, 2.e-4), max_nodes=20_000)
    sol = solve_bvp(rhs, bc, warm.x, warm.y, tol=tol, max_nodes=60_000)
    if not sol.success:
        raise RuntimeError(f"{point}: {sol.message}")
    wi, di, wo, _ = sol.y
    if np.any(wi[1:] >= sol.x[1:]) or di[0] >= 1 or np.any(wo >= np.exp(rate*sol.x)):
        raise ArithmeticError("nonpositive field")

    def profile(x):
        x = np.asarray(x, float)
        if np.any((x < 1) | (x > end)):
            raise ValueError("outside the exterior mesh")
        w, dw = sol.sol(np.log(x)/rate)[2:]
        return 1-w/x, (w-x*dw)/x**2

    return profile


def power_force(point: PowerSphere, tol=1.e-7, lengths=14., points=520):
    """Free-space force from the gradient, not the integral reconstruction."""
    profile = power_profile(point, tol, lengths, points)

    def direct(x):
        return 2*point.beta**2*np.asarray(x)**2*profile(x)[1]/point.charge_scale

    return direct


def limiting_radius():
    """No fit: z=m_bg*r at the joint dense/long-range n=1 limit."""
    from scipy.special import exp1

    def residual(z):
        g = exp1(z)+(z-1)/(1+z)*np.exp(2*z)*exp1(3*z)
        return g - np.log(3.) + 2/3

    return brentq(residual, 1.e-7, 5., xtol=1.e-14)


def thin_pairs(p):
    """Stable MS/AS and LBU/BCH charges as the fractional width goes to zero.

    Avoid subtraction of almost equal cubes and of the two form factors.
    Evaluate AS via the integral over the thin shell (Gauss-Legendre).
    For the LBU cubic, solve for v=(1-t)/epsilon instead of t.
    """
    eps, mu = p.epsilon, p.mu_out
    if not (getattr(p, "n", 1.) == 1 and 0 < eps < .1 and 0 < mu < .035):
        raise ValueError("thin_pairs is for the n=1 thin, long-range study")

    def width(e):
        return 2*e/(1+np.sqrt(1-2*e))

    def fraction(d):
        return d*(3-3*d+d*d)

    def shifted(v):
        return 1+mu-v+.5*(1-mu)*eps*v*v+mu*eps**2*v**3/3

    dl = eps*brentq(shifted, 0., 2., xtol=1.e-15)
    db = width(1/(3*p.charge_scale))
    d = width(eps)
    nodes, weights = np.polynomial.legendre.leggauss(8)
    t = 1-.5*d*(1+nodes)
    active = 1.5*d*np.exp(-mu)*np.dot(weights, t*np.sinh(mu*t)/mu)
    return (fraction(d), active), (fraction(dl)/(1+mu), np.exp(-mu)*fraction(db))
