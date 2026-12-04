"""Composite rules on m uniform panels, with point evaluation counts."""

from dataclasses import dataclass
from numbers import Integral

import numpy as np
from scipy.linalg import eigh_tridiagonal


@dataclass(frozen=True)
class QuadratureRule:
    """A named configuration shared by the GUI and benchmark."""

    name: str
    label: str
    method: str
    q: int | None = None


QUADRATURE_RULES = (
    QuadratureRule("gauss1", "Gauss 1", "gauss", 1),
    QuadratureRule("gauss2", "Gauss 2", "gauss", 2),
    QuadratureRule("trapezoid", "Trapezoid", "trapezoid"),
    QuadratureRule("simpson", "Simpson", "simpson"),
)


def positive_integer(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def golub_welsch(q):
    """Legendre nodes and weights on [-1,1] from its Jacobi matrix.

    J has zero diagonal and beta_k = k/sqrt(4*k*k-1). Eigenvalues
    are nodes; twice the squared first eigenvector components are weights.
    Only the tridiagonal eigensolver is delegated to SciPy.
    """
    q = positive_integer(q, "q")
    if q == 1:
        return np.array([0.0]), np.array([2.0])
    k = np.arange(1, q, dtype=float)
    nodes, vectors = eigh_tridiagonal(np.zeros(q), k/np.sqrt(4*k*k-1))
    return nodes, 2*vectors[0, :]**2


@dataclass(frozen=True)
class PanelIntegrals:
    edges: np.ndarray
    values: np.ndarray
    evaluations: int


def integrate_panels(function, m, method="gauss", q=2):
    """Integrate each panel of [0,1]. Simpson uses midpoint + endpoints.

    Counts scalar abscissas, even when one vectorized Python call is used.
    Shared endpoints are evaluated once for trapezoid and Simpson.
    """
    m = positive_integer(m, "m")
    edges = np.linspace(0.0, 1.0, m+1)
    widths = np.diff(edges)
    if method == "gauss":
        nodes, weights = golub_welsch(q)
        samples = edges[:-1, None] + widths[:, None]*(nodes+1)/2
        values = np.asarray(function(samples), dtype=float)
        integrals = widths/2 * (values @ weights)
        count = m*q
    elif method in ("trapezoid", "simpson"):
        values = np.asarray(function(edges), dtype=float)
        if method == "trapezoid":
            integrals = widths*(values[:-1]+values[1:])/2
            count = m+1
        else:
            mid = np.asarray(function((edges[:-1]+edges[1:])/2), dtype=float)
            integrals = widths*(values[:-1]+4*mid+values[1:])/6
            count = 2*m+1
    else:
        raise ValueError("method must be gauss, trapezoid or simpson")
    if integrals.shape != (m,) or not np.all(np.isfinite(integrals)):
        raise ValueError("Integrand must return finite values with the input shape")
    return PanelIntegrals(edges, integrals, count)
