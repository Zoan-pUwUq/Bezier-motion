"""Independent adaptive QUADPACK integration and bracketed inversion.

This module is for validation only, never for animation or timed algorithms.
"""

import warnings

import numpy as np
from scipy.integrate import IntegrationWarning, quad
from scipy.optimize import brentq

from .curve import unit_parameter


class ReferenceArc:
    def __init__(self, curve, tolerance=1e-12):
        if not np.isfinite(tolerance) or not 5e-15 <= tolerance <= 1e-3:
            raise ValueError("reference tolerance must be in [5e-15, 1e-3]")
        self.curve = curve
        self.tolerance = tolerance
        self.evaluations = 0
        self.max_quad_error_estimate = 0.0
        self._cache = {0.0: 0.0}
        # Split at stationary parameters, including the non-smooth |B'| cusp.
        d = 3*np.diff(curve.points, axis=0)
        coeff = np.array([d[0]-2*d[1]+d[2], 2*(d[1]-d[0]), d[0]])
        coordinate = int(np.argmax(np.max(np.abs(coeff), axis=0)))
        roots = np.roots(np.trim_zeros(coeff[:, coordinate], "f"))
        scale = max(1.0, float(np.max(np.abs(d))))
        self.breakpoints = sorted({float(r.real) for r in roots
                                   if abs(r.imag) < 1e-12 and 0 < r.real < 1
                                   and curve.speed(r.real) <= 1e-10*scale})
        self.length = self.arc(1.0)

    def _speed(self, t):
        self.evaluations += 1
        return float(self.curve.speed(t))

    def arc(self, t):
        t = float(unit_parameter(t))
        if t not in self._cache:
            with warnings.catch_warnings():
                warnings.simplefilter("error", IntegrationWarning)
                value, error = quad(self._speed, 0, t,
                                    epsabs=self.tolerance, epsrel=self.tolerance,
                                    limit=300,
                                    points=[p for p in self.breakpoints if p < t])
            self.max_quad_error_estimate = max(self.max_quad_error_estimate, error)
            self._cache[t] = value
        return self._cache[t]

    def arcs(self, parameters):
        parameters = unit_parameter(parameters)
        return np.array([self.arc(t) for t in parameters.flat]).reshape(parameters.shape)

    def inverse(self, distance):
        if not np.isfinite(distance):
            raise ValueError("distance must be finite")
        if distance <= 0 or self.length == 0:
            return 0.0
        if distance >= self.length:
            return 1.0
        return brentq(lambda t: self.arc(t)-distance, 0, 1,
                      xtol=self.tolerance, rtol=max(self.tolerance, 1e-14))
