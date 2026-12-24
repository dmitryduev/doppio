"""Coherent transfer between a tracked line and nearby continuum sources.

All phases here are radians. Times share one UTC origin. A positive station
phase enters as second minus first. A positive east offset contributes
-2 pi f u east to an IDI visibility. Weights are inverse variances of one
real or imaginary component, not visibility amplitudes.
"""

from dataclasses import dataclass, replace
import numpy as np

TAU = 2 * np.pi
MAS = np.deg2rad(1 / 3_600_000)


@dataclass(frozen=True)
class Vis:
    """One pointing, one circular hand, row-major arrays of complex visibilities.

    time in seconds, a and b zero-based antenna indices, uvw in seconds,
    freq in Hz, elevation at a and b in radians, direction (RA, Dec) in
    radians. Use the same station list and time origin for every pointing.
    """

    stations: tuple[str, ...]
    time: np.ndarray
    a: np.ndarray
    b: np.ndarray
    uvw: np.ndarray
    freq: np.ndarray
    vis: np.ndarray
    weight: np.ndarray
    elevation: np.ndarray
    direction: tuple[float, float]
    day: int = 0

    def __post_init__(self):
        n, k = self.time.size, self.freq.size
        if not n or not k or len(set(self.stations)) != len(self.stations):
            raise ValueError("need data, frequencies and distinct stations")
        for arr, shape in [(self.time, (n,)), (self.a, (n,)), (self.b, (n,)), (self.uvw, (n, 3)),
                           (self.freq, (k,)), (self.weight, (n, k)), (self.elevation, (n, 2))]:
            if arr.shape != shape or not np.isfinite(arr).all():
                raise ValueError(f"expected finite values of shape {shape}")
        if any(s.dtype.kind not in "iu" or s.max() >= len(self.stations) or s.min() < 0 for s in (self.a, self.b)):
            raise ValueError("invalid station index")
        if (self.a == self.b).any() or (self.freq <= 0).any() or (self.weight < 0).any():
            raise ValueError("need cross correlations, positive frequencies and nonnegative weights")
        if self.vis.shape != (n, k) or not np.isfinite(self.vis[self.weight > 0]).all():
            raise ValueError("invalid unflagged visibility")
        if len(self.direction) != 2 or not np.isfinite(self.direction).all():
            raise ValueError("need RA and Dec")

    def select(self, rows):
        """Subset by row mask or array of row numbers."""
        return replace(self, **{key: getattr(self, key)[rows] for key in
                                ("time", "a", "b", "uvw", "vis", "weight", "elevation")})

    def design(self):
        """Derivatives of baseline phase per mas in the tangent plane."""
        return -TAU * MAS * self.uvw[:, None, :2] * self.freq[None, :, None]

    def incidence(self):
        """Map station terms to baseline differences in row order."""
        eye = np.eye(len(self.stations))
        return eye[self.b] - eye[self.a]

