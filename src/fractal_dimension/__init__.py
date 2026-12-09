"""Box-counting dimension estimates for finite Koch and Sierpiński approximants."""

from .boxcount import box_count, count_segments, count_triangles
from .fractals import (
    DEFAULT_SPECS,
    generate_koch_curve,
    generate_sierpinski_triangle,
    get_koch_vertices,
    get_sierpinski_triangles,
)
from .pipeline import FractalExperiment
from .regression import fit_scaling_relationship, local_slopes, summarize_windows

__all__ = [
    "DEFAULT_SPECS",
    "FractalExperiment",
    "box_count",
    "count_segments",
    "count_triangles",
    "fit_scaling_relationship",
    "generate_koch_curve",
    "generate_sierpinski_triangle",
    "get_koch_vertices",
    "get_sierpinski_triangles",
    "local_slopes",
    "summarize_windows",
]
