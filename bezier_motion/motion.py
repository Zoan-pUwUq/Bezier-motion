"""Arc-length lookup and wall-clock-independent motion parameters."""

from dataclasses import dataclass

import numpy as np

from .quadrature import integrate_panels


@dataclass(frozen=True)
class ArcLengthTable:
    t: np.ndarray
    s: np.ndarray
    evaluations: int = 0

    def __post_init__(self):
        t = np.array(self.t, dtype=float, copy=True)
        s = np.array(self.s, dtype=float, copy=True)
        if (t.ndim != 1 or len(t) < 2 or s.shape != t.shape
                or not np.all(np.isfinite(t)) or not np.all(np.isfinite(s))
                or t[0] != 0 or t[-1] != 1 or np.any(np.diff(t) <= 0)
                or s[0] != 0 or np.any(np.diff(s) < 0)):
            raise ValueError("Invalid monotone arc-length table")
        t.setflags(write=False)
        s.setflags(write=False)
        object.__setattr__(self, "t", t)
        object.__setattr__(self, "s", s)

    @property
    def length(self):
        return float(self.s[-1])

    def inverse(self, distance):
        distance = np.asarray(distance, dtype=float)
        if not np.all(np.isfinite(distance)):
            raise ValueError("distance must be finite")
        if self.length == 0:
            return np.zeros_like(distance)
        target = np.clip(distance, 0, self.length)
        # side='right' skips repeated lengths (a plateau) safely.
        hi = np.clip(np.searchsorted(self.s, target, side="right"), 1, len(self.s)-1)
        lo = hi-1
        ds = self.s[hi]-self.s[lo]
        fraction = np.divide(target-self.s[lo], ds,
                             out=np.zeros_like(target), where=ds > 0)
        result = self.t[lo]+fraction*(self.t[hi]-self.t[lo])
        return np.where(target <= 0, 0, np.where(target >= self.length, 1, result))


def build_table(curve, m=64, method="gauss", q=2):
    panels = integrate_panels(curve.speed, m, method, q)
    if np.any(panels.values < 0):
        raise ValueError("Arc-length increments cannot be negative")
    return ArcLengthTable(panels.edges, np.r_[0, np.cumsum(panels.values)],
                          panels.evaluations)


def motion_parameters(table, tau, duration):
    """Return t_uniform, t_arc, s_target for a shared completion time T.

    v = L_est/T; s_target = min(v*tau, L_est) is a commanded distance,
    not independently verified distance traveled.
    """
    if not np.isfinite(duration) or duration <= 0:
        raise ValueError("duration T must be finite and positive")
    tau = np.asarray(tau, dtype=float)
    if not np.all(np.isfinite(tau)) or np.any(tau < 0):
        raise ValueError("tau must be finite and nonnegative")
    uniform = np.clip(tau/duration, 0, 1)
    target = uniform*table.length
    return uniform, table.inverse(target), target


def motion_speeds(curve, table, tau, duration):
    """Instantaneous speeds during motion, including one-sided knot values.

    The inverse table is piecewise linear. Its slope determines dt/dtau;
    applying the chain rule gives speed = ||B'(t)|| * dt/dtau.
    Values at and after completion use the interior endpoint convention,
    matching a plot of motion on [0, T], rather than the stopped state.
    """
    uniform, arc, _ = motion_parameters(table, tau, duration)
    hi = np.clip(np.searchsorted(table.t, arc, side="right"), 1, len(table.t)-1)
    ds = table.s[hi] - table.s[hi-1]
    dt = table.t[hi] - table.t[hi-1]
    parameter_rate = np.divide(
        table.length*dt/duration, ds,
        out=np.zeros_like(ds), where=ds > 0,
    )
    return curve.speed(uniform)/duration, curve.speed(arc)*parameter_rate
