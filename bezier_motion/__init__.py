"""Numerical core for the Bezier Motion Lab (no GUI imports)."""

from .curve import CubicBezier
from .quadrature import golub_welsch
from .motion import ArcLengthTable, build_table, motion_parameters, motion_speeds

__all__ = [
    "CubicBezier", "golub_welsch", "ArcLengthTable", "build_table",
    "motion_parameters", "motion_speeds",
]
