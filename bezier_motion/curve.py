"""A single planar cubic Bezier curve; t is a parameter, never time."""

from dataclasses import dataclass

import numpy as np


def unit_parameter(t):
    t = np.asarray(t, dtype=float)
    if not np.all(np.isfinite(t)) or np.any((t < 0) | (t > 1)):
        raise ValueError("t must be finite and in [0, 1]")
    return t


@dataclass(frozen=True)
class CubicBezier:
    points: np.ndarray

    def __post_init__(self):
        points = np.array(self.points, dtype=float, copy=True)
        if points.shape != (4, 2) or not np.all(np.isfinite(points)):
            raise ValueError("Expected four finite 2D control points")
        points.setflags(write=False)
        object.__setattr__(self, "points", points)

    def position(self, t):
        t = unit_parameter(t)[..., None]
        p = self.points
        return ((1-t)**3*p[0] + 3*(1-t)**2*t*p[1]
                + 3*(1-t)*t**2*p[2] + t**3*p[3])

    def derivative(self, t):
        t = unit_parameter(t)[..., None]
        d = np.diff(self.points, axis=0)
        return 3*((1-t)**2*d[0] + 2*(1-t)*t*d[1] + t**2*d[2])

    def speed(self, t):
        """g(t) = ||B'(t)||, in distance per unit parameter."""
        return np.linalg.norm(self.derivative(t), axis=-1)


def example_curves():
    return {
        "uniform_line": CubicBezier([[0, 0], [1, 0], [2, 0], [3, 0]]),
        "nonuniform_line": CubicBezier([[0, 0], [0.05, 0], [0.3, 0], [3, 0]]),
        "s_curve": CubicBezier([[0, 0], [0.5, 3], [2.5, -2], [3, 1]]),
        "loop": CubicBezier([[0, 0], [3, 4], [-3, 4], [0, 0]]),
        "cusp": CubicBezier([[0, 0], [1, 0], [-1, 0], [0, 0]]),
        "stationary": CubicBezier(np.zeros((4, 2))),
    }
