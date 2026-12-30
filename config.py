"""Illustrative dimensions in micrometres. Edit these defaults or use the CLI."""

from dataclasses import astuple, dataclass
from math import isfinite


@dataclass(frozen=True)
class Config:
    length: float = 32.0
    rail: float = 2.0
    height: float = 10.0
    width: float = 4.0
    pitch: float = 14.0
    depth: float = 4.0  # constant thickness perpendicular to the drawing
    radius: float = 0.0  # centred circular cavity, left via
    current: float = 0.01  # total current in amperes
    size: float = 0.42  # nominal mesh spacing

    k_cu: float = 400.0
    k_gap: float = 1.4
    sink: float = 293.15
    alpha: float = 0.00393
    relaxation: float = 0.7
    tolerance: float = 1e-7
    iterations: int = 40
    diffusivity: float = 1e-16
    charge: float = -5
    duration: float = 10000
    steps: int = 20
    duty: float = 1.0
    atomic_volume: float = 1.18e-29
    heat_transport: float = 0.1
    nucleation: float = 0.001
    growth_time: float = 1000
    failure_fraction: float = 0.1
    stress_free: float = 293.15
    young_cu: float = 121e9
    young_gap: float = 70e9
    nu_cu: float = 0.34
    nu_gap: float = 0.16
    cte_cu: float = 17.3e-6
    cte_gap: float = 0.6e-6

    @property
    def centres(self):
        return ((self.length - self.pitch) / 2, (self.length + self.pitch) / 2)

    def check(self):
        if not (
            0 < self.duty <= 1
            and self.atomic_volume > 0
            and 0 <= self.nucleation < 1
            and self.growth_time > 0
            and self.failure_fraction > 0
        ):
            raise ValueError(
                "Check duty (0,1], positive atomic volume, growth time and failure fraction, and nucleation in [0,1)"
            )
        if min(self.diffusivity, self.duration, self.steps) <= 0 or not isinstance(
            self.steps, int
        ):
            raise ValueError(
                "Positive diffusivity, duration and integer steps required"
            )
        if min(self.stress_free, self.young_cu, self.young_gap) <= 0 or not all(
            -1 < n < 0.5 for n in (self.nu_cu, self.nu_gap)
        ):
            raise ValueError(
                "Require positive reference K, positive moduli and -1 < Poisson ratio < 0.5"
            )
        if not (
            0 < self.relaxation <= 1
            and self.tolerance > 0
            and self.alpha >= 0
            and isinstance(self.iterations, int)
            and self.iterations > 0
        ):
            raise ValueError(
                "Require 0 < relaxation <= 1, positive tolerance and iteration count, and nonnegative alpha"
            )
        if not (
            all(map(isfinite, astuple(self)))
            and self.width < self.pitch < self.length - self.width
            and 0 <= self.radius < self.width / 2
            and 2 * self.radius < self.height
            and min(
                self.width,
                self.height,
                self.depth,
                self.current,
                self.rail,
                self.size,
                self.k_cu,
                self.k_gap,
                self.sink,
            )
            > 0
        ):
            raise ValueError("Check via clearance, dimensions, current and mesh size.")


@dataclass(frozen=True)
class Physics:
    electrical: bool = True
    joule: bool = True
    thermal: bool = False
    feedback: bool = False
    diffusion: bool = False
    electromigration: bool = False
    mechanics: bool = False
    expansion: bool = False
    stress_migration: bool = False
    thermomigration: bool = False
    voids: bool = False
    failure: bool = False

    def check(self):
        if self.stress_migration and not (self.expansion and self.diffusion):
            raise ValueError("--stress_migration requires --expansion and --diffusion")
        if self.thermomigration and not (self.thermal and self.diffusion):
            raise ValueError("--thermomigration requires --thermal and --diffusion")
        if self.voids and not self.diffusion:
            raise ValueError("--voids requires --diffusion")
        if self.failure and not (self.voids and self.electrical):
            raise ValueError("--failure requires --voids and --electrical")
        if self.electromigration and not self.diffusion:
            raise ValueError("--electromigration requires --diffusion")
        if self.electromigration and not self.electrical:
            raise ValueError("--electromigration requires electrical conduction")
        if self.expansion and not (self.mechanics and self.thermal):
            raise ValueError("--expansion requires --mechanics and --thermal")
        if self.feedback and not self.thermal:
            raise ValueError("--feedback requires --thermal")
        if self.joule and not self.electrical:
            raise ValueError(
                "Joule heating requires electrical conduction. Use --no-joule."
            )
        if self.thermal and not self.joule:
            raise ValueError("Thermal requires Joule heating in this workflow.")


# Adapted thermal TSV dimensions. See README for source and assumptions.
TSV = Config(width=10, height=20, depth=10, pitch=25, length=55, size=0.8)
