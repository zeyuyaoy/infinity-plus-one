"""Count boxes across scales and fit log–log slopes over scale windows."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, Tuple

import numpy as np
import pandas as pd

from .boxcount import box_count, count_segments, count_triangles, _records
from .fractals import (
    DEFAULT_SPECS,
    FractalSpec,
    get_koch_vertices,
    get_sierpinski_triangles,
    sample_koch_with_epsilon,
    sample_sierpinski_with_epsilon,
)
from .regression import summarize_windows


@dataclass
class ExperimentResult:
    """Box counts (``counts``) and window regression diagnostics (``regressions``)."""

    counts: pd.DataFrame
    regressions: pd.DataFrame


class FractalExperiment:
    """Count boxes on the dyadic scales 2**(-i) for i in eps_powers."""

    def __init__(self, eps_powers: Iterable[int] = range(1, 11), method: str = "exact") -> None:
        if method not in ("exact", "sampled"):
            raise ValueError("method must be 'exact' or 'sampled'")
        self.epsilons = np.array([2.0 ** (-i) for i in eps_powers])
        self.method = method
        self.specs: Dict[str, FractalSpec] = {s.name: s for s in DEFAULT_SPECS}

    def geometry(self, name: str, iterations: int):
        """Return the Koch vertices or the list of Sierpiński triangles."""
        if name == "koch":
            return get_koch_vertices(iterations)
        if name == "sierpinski":
            return get_sierpinski_triangles(iterations)
        raise ValueError(f"Unknown fractal: {name}")

    def count(
            self,
            name: str,
            iterations: int,
            eps: float,
            *,
            method: str | None = None,
            offset: Tuple[float, float] = (0.0, 0.0),
            density: float = 1.0,
    ) -> int:
        """Count occupied cells at one scale.

        The default counts intersections with the geometry. Use method="sampled"
        to count cells hit by a point cloud. Density affects only sampling.
        """
        method = self.method if method is None else method
        if method not in ("exact", "sampled"):
            raise ValueError("method must be 'exact' or 'sampled'")
        geom = self.geometry(name, iterations)
        if method == "exact":
            fn = count_segments if name == "koch" else count_triangles
            return fn(geom, eps, offset=offset)
        sampler = sample_koch_with_epsilon if name == "koch" else sample_sierpinski_with_epsilon
        pts = sampler(geom, eps / density)
        return int(box_count(pts, [eps], offset=offset)["counts"].iloc[0])

    def counts_table(self, name: str, iterations: int, epsilons=None, **kw) -> pd.DataFrame:
        """Return box counts ordered from coarse to fine."""
        eps = self.epsilons if epsilons is None else np.asarray(epsilons, dtype=float)
        return _records(eps, [self.count(name, iterations, e, **kw) for e in eps])

    def run(self, name: str, iterations: int, **kw) -> ExperimentResult:
        """Return box counts and regressions for the scale windows."""
        counts = self.counts_table(name, iterations, **kw)
        regressions = summarize_windows(
            counts["log_epsilon"].to_numpy(),
            counts["log_counts"].to_numpy(),
            theoretical_dimension=self.specs[name].theoretical_dimension,
        )
        return ExperimentResult(counts=counts, regressions=regressions)

    def run_density_check(self, name: str, iterations: int, quick: bool = False) -> pd.DataFrame:
        """Compare counts at base and double sampling density with geometric counts.

        delta_percent measures the absolute difference relative to the doubled
        count. deficit_percent measures the shortfall relative to the geometric
        count. Both samplers can miss the same cells.
        """
        eps_list = self.epsilons[::2] if quick else self.epsilons
        rows = []
        for eps in eps_list:
            n1 = self.count(name, iterations, eps, method="sampled")
            n2 = self.count(name, iterations, eps, method="sampled", density=2.0)
            ne = self.count(name, iterations, eps, method="exact")
            rows.append(
                {
                    "epsilon": eps,
                    "log_epsilon": np.log(eps),
                    "N_sampled": n1,
                    "N_sampled_2x": n2,
                    "N_exact": ne,
                    "delta_percent": 100 * abs(n2 - n1) / n2,
                    "deficit_percent": 100 * (ne - n1) / ne,
                }
            )
        return pd.DataFrame(rows)
