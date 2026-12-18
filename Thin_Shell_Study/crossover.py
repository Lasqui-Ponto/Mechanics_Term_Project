"""Single-crossing diagnostics for an isolated overdense sphere.

All distances are in units of R. The two approximations have a common
positive Yukawa kernel and differ ONLY in their constant scalar charges.
No experimental threshold enters the ranking. See the reports for the
Wronskian proof; it does not apply inside a finite chamber.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import exp1

from .thin_shell_model import ThinShellPoint, q_matched_shell, q_yukawa_matched


def charges(point):
    high, low = q_matched_shell(point), q_yukawa_matched(point)
    if not (high > low > 0):
        raise ValueError("expected Q_MS > Q_AS > 0 for the two distinct models")
    return high, low


def interior_root(f, left, right):
    """Strict sign change only. A tie at either endpoint is not a reversal."""
    a, b = float(f(left)), float(f(right))
    if not (0 < left < right and np.isfinite([a, b]).all()):
        raise ValueError("invalid endpoints")
    if a == 0 or b == 0 or np.signbit(a) == np.signbit(b):
        return None
    return float(brentq(f, left, right, xtol=1.e-11))


def sampled_reversals(difference):
    """Return counts in each direction, skipping ties; positive means MS wins."""
    d = np.asarray(difference, dtype=float)
    if d.ndim == 0 or d.shape[-1] < 2 or not np.isfinite(d).all():
        raise ValueError("need at least two finite samples")
    # Propagate the sign at the last non-tie, keeping leading ties at zero.
    index = np.maximum.accumulate(np.where(d != 0, np.arange(d.shape[-1]), 0), axis=-1)
    signs = np.sign(np.take_along_axis(d, index, axis=-1))
    changes = np.diff(signs, axis=-1)
    return (np.count_nonzero(changes == -2, axis=-1),
            np.count_nonzero(changes == 2, axis=-1))


def charge_at_second_order(mu, scale, q_far, x):
    """O(A^2) exterior expansion for s Q_grad, divided by s; A=s Q_far.

    Requires a far-field amplitude. It is not a parameter-only solution.
    Validated here only for mu*x <= 6.
    """
    a = scale * q_far
    t = mu * np.asarray(x)
    if not (mu > 0 and scale > 0 and q_far > 0 and np.all((t >= mu) & (t <= 6.00001))):
        raise ValueError("expected positive inputs and 1 <= x <= 6 / mu")
    correction = exp1(t) + (t - 1) / (t + 1) * np.exp(2*t) * exp1(3*t)
    return q_far * (1 + 0.75 * mu * a * np.exp(mu) * correction)


def quadratic_prediction(point, q_far, left=1.02, right=20.0):
    midpoint = sum(charges(point)) / 2
    return interior_root(lambda x: charge_at_second_order(
        point.mu_out, point.charge_scale, q_far, x) - midpoint, left, right)


def _solve_field(point, cells, end):
    """Mass-lumped linear elements for w=x(1-u); Newton on a graded mesh.

    Unlike the reference collocation solve, no field gradient is an unknown.
    Use exact half-element volumes at the interface (the density jumps).
    The matrix has one row per noncentral node and a Robin term at end.
    """
    mu, delta = point.mu_out, point.density_contrast
    n = getattr(point, "n", 1.)
    if cells < 16 or not (end > 1 and np.isfinite(end)):
        raise ValueError("invalid mesh")
    t = np.linspace(0., 1., cells + 1)
    width = min(1., 1. / point.mu_in)
    exterior = 1 + width * np.expm1(t * np.log1p((end - 1) / width))
    x = np.r_[1 - (1 - t[:-1])**2, exterior]
    h = np.diff(x)
    nodes = x[1:]
    volume = .5 * (h + np.r_[h[1:], 0.])
    density = np.where(nodes <= 1., delta, 1.)
    density[cells-1] = (delta*h[cells-1] + h[cells]) / (h[cells-1] + h[cells])
    stiffness = 1/h + np.r_[1/h[1:], mu]
    bands = np.zeros((3, len(nodes)))
    bands[0, 1:] = bands[2, :-1] = -1/h[1:]
    w = (1 - point.phi_core_ratio) * np.minimum(nodes, 1.) * np.exp(-mu*np.maximum(nodes-1, 0.))
    for _ in range(60):
        u = 1 - w/nodes
        if np.any(u <= 0):
            raise ArithmeticError("nonpositive field in the radial solve")
        slope = np.diff(np.r_[0., w])/h
        reaction = mu**2 / (n+1) * nodes * (u**(-n-1) - density)
        residual = slope - np.r_[slope[1:], -mu*w[-1]] + volume*reaction
        bands[1] = stiffness + volume * mu**2 / u**(n+2)
        step = solve_banded((1, 1), bands, -residual)
        w += step
        if np.max(np.abs(step)) < 2.e-12 and np.all((w > 0) & (w < nodes)):
            return nodes[cells-1:], w[cells-1:]
    raise ArithmeticError("radial field did not converge")

def radial_prediction(point, cells=1024, left=1.02, right=20., outer_lengths=12.,
                      pair=None):
    """Predict a crossing from delta and mu alone by a second discretization.

    Reconstruct Q_grad by an exterior integral of the field, never by reading
    a force, a crossing bracket or a fitted charge from the reference data.
    The returned root is numerical, not a closed-form expression.
    """
    if not (1 < left < right and outer_lengths > 0):
        raise ValueError("invalid search interval or outer boundary")
    x, effective = radial_curve(point, cells, max(2*right, outer_lengths/point.mu_out))
    midpoint = sum(charges(point) if pair is None else pair)/2
    return interior_root(lambda r: np.interp(r, x, effective) - midpoint, left, right)


def radial_curve(point, cells, end):
    """Obtain the full exterior curve once for any number of charge pairs."""
    mu, scale = point.mu_out, point.charge_scale
    x, w = _solve_field(point, cells, end)
    y = w/x
    # w'' - mu^2 w = N; (exp(-mu*x) (w' + mu*w))' = exp(-mu*x) N.
    # Algebraically factor N to avoid subtracting nearly equal numbers.
    n = getattr(point, "n", 1.)
    if n == 1:
        source = .5*mu**2 * x * y**2 * (3 - 2*y) / (1 - y)**2
    else:
        source = mu**2*x * (np.expm1(-(n+1)*np.log1p(-y))/(n+1) - y)
    weighted = np.exp(-mu*x) * source
    strips = .5*(weighted[1:] + weighted[:-1])*np.diff(x)
    integral = np.exp(mu*x) * np.r_[np.cumsum(strips[::-1])[::-1], 0.]
    effective = np.exp(mu*(x-1)) * (w + x*integral/(1+mu*x)) / scale
    if not np.all(np.isfinite(effective)):
        raise ArithmeticError("nonfinite charge estimate")
    return x, effective


class ExteriorGrid:
    """Quadrature shared by the one-point predictor and its stability audit."""

    def __init__(self, point, alpha_far, cells=2048, left=1.02, right=20.):
        if not (point.beta == 1 and getattr(point, "n", 1.) == 1
                and np.isfinite(alpha_far) and alpha_far > 0
                and 1 < left < right and cells >= 16):
            raise ValueError("need a positive outer sample, n=beta=1 and a valid grid")
        self.mu = point.mu_out
        self.scale = point.charge_scale
        self.b = cells
        self.x = np.r_[np.geomspace(left, right, cells+1),
                       np.geomspace(right, max(2*right, 16/self.mu), cells+1)[1:]]
        self.decay = np.exp(-self.mu*(self.x-1))
        self.outer = self.scale*alpha_far / (2*(1+self.mu*right)*self.decay[cells])
        self.target = self.scale*sum(charges(point))/2

    def source(self, h, derivative=False):
        y = h*self.decay/self.x
        if np.any((y < 0) | (y >= 1)):
            raise ArithmeticError("exterior expansion left its physical domain")
        if derivative:
            return self.mu**2 * np.expm1(-3*np.log1p(-y))
        return .5*self.mu**2*self.x*y**2*(3-2*y)/((1-y)**2*self.decay)

    def transforms(self, f):
        def integral(values):
            strips = .5*(values[1:]+values[:-1])*np.diff(self.x)
            return np.r_[np.cumsum(strips[::-1])[::-1], 0.]

        i = integral(self.decay**2*f)/self.decay**2
        return (integral(f)-i)/(2*self.mu), self.x*i/(1+self.mu*self.x)

    def contraction(self):
        """Sufficient box and Lipschitz tests for this finite trapezoidal map.

        A failed search is inconclusive. These are floating point checks,
        not interval arithmetic or bounds on the infinite-domain tail.
        """
        limit = self.x[0]/self.decay[0]
        # Seek a supersolution of M >= B + C_M(a) with positive slack.
        bound = self.outer * 1.001
        for _ in range(40):
            if bound >= limit:
                break
            c, d = self.transforms(self.source(bound))
            if self.outer <= c[self.b]+d[self.b]:
                break
            if self.outer + c[0] < bound:
                dc, dd = self.transforms(self.source(bound, derivative=True))
                q = dc[0]+dc[self.b]+dd[self.b]
                if q < 1:
                    return bound, q
                break
            bound = (self.outer + c[0]) * 1.001
        return None, None

    def iterate(self, iterations=4, tangent=False):
        """Root, relative condition number and final sup-norm increment."""
        if iterations < 1:
            raise ValueError("positive iteration count required")
        h = np.full_like(self.x, self.outer)
        sensitivity = np.ones_like(h)
        for _ in range(iterations):
            if tangent:
                dc, dd = self.transforms(self.source(h, derivative=True)*sensitivity)
                sensitivity = 1 - dc[self.b] - dd[self.b] + dc
            c, d = self.transforms(self.source(h))
            amplitude = self.outer - c[self.b] - d[self.b]
            old, h = h, amplitude + c
        values = h+d
        root = interior_root(lambda r: np.interp(r, self.x, values)-self.target,
                             self.x[0], self.x[self.b])
        kappa = None
        if root is not None and tangent:
            j = np.searchsorted(self.x, root)
            slope = (values[j]-values[j-1])/(self.x[j]-self.x[j-1])
            response = np.interp(root, self.x, sensitivity+dd)
            kappa = abs(self.outer*response/(root*slope))
        return root, kappa, np.max(abs(h-old))


def anchored_prediction(point, alpha_far, iterations=4, cells=2048, left=1.02, right=20.):
    """Predict a reversal from one force ratio at the outer radius (n=1).

    No inner gradients or BVP are used; the fourth iterate is the default.
    """
    return ExteriorGrid(point, alpha_far, cells, left, right).iterate(iterations)[0]
