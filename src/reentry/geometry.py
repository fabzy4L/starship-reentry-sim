"""2D side-view geometry: Starship approximated as a stadium (capsule) shape.

Length L, radius R, centre (cx, cy), axis inclined at angle of attack alpha
to a freestream moving in +x. Belly faces -x (upstream).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

STARSHIP_LENGTH = 50.0  # m
STARSHIP_RADIUS = 4.5   # m (9 m diameter)


@dataclass(frozen=True)
class Stadium:
    length: float = STARSHIP_LENGTH
    radius: float = STARSHIP_RADIUS
    cx: float = 0.0
    cy: float = 0.0
    alpha_deg: float = 65.0

    @property
    def half_seg(self) -> float:
        return self.length / 2 - self.radius

    @property
    def axis(self) -> np.ndarray:
        a = np.radians(self.alpha_deg)
        return np.array([np.cos(a), np.sin(a)])

    def signed_distance(self, x: np.ndarray, y: np.ndarray):
        """Signed distance to surface (negative inside) and outward normal."""
        ax, ay = self.axis
        dx, dy = x - self.cx, y - self.cy
        s = np.clip(dx * ax + dy * ay, -self.half_seg, self.half_seg)
        vx = x - (self.cx + ax * s)
        vy = y - (self.cy + ay * s)
        r = np.hypot(vx, vy)
        r = np.where(r == 0, 1e-9, r)
        return r - self.radius, vx / r, vy / r

    def cross_section(self) -> Circle:
        """Hull cross-section normal to the axis: the 2D slice that matches the
        swept-cylinder correlation (independence principle, crossflow V sin alpha)."""
        return Circle(radius=self.radius, cx=self.cx, cy=self.cy)

    def outline(self, offset: float = 0.0, n_arc: int = 60, n_side: int = 60) -> np.ndarray:
        """Closed polyline of the surface offset outward by `offset` metres.

        n_arc points on each end cap, n_side interior points on each straight side
        (the belly and the back), so quantities sampled on the outline cover the whole hull.
        """
        a = np.radians(self.alpha_deg)
        ax, ay = self.axis
        rr = self.radius + offset
        h = self.half_seg
        t1 = np.linspace(a - np.pi / 2, a + np.pi / 2, n_arc)
        t2 = np.linspace(a + np.pi / 2, a + 3 * np.pi / 2, n_arc)
        p1 = np.c_[self.cx + ax * h + rr * np.cos(t1), self.cy + ay * h + rr * np.sin(t1)]
        p2 = np.c_[self.cx - ax * h + rr * np.cos(t2), self.cy - ay * h + rr * np.sin(t2)]
        # Interior points only: the side ends are the cap ends already in p1 and p2.
        f = np.linspace(0.0, 1.0, n_side + 2)[1:-1, None]
        belly = p1[-1] + f * (p2[0] - p1[-1])
        back = p2[-1] + f * (p1[0] - p2[-1])
        return np.vstack([p1, belly, p2, back, p1[:1]])


@dataclass(frozen=True)
class Circle:
    """Hull cross-section seen along the axis: a circle of the hull radius.

    In this slice the freestream is the crossflow component V sin(alpha), still
    moving in +x; the spanwise component V cos(alpha) runs along the axis and is
    not resolved by a 2D planar run.
    """

    radius: float = STARSHIP_RADIUS
    cx: float = 0.0
    cy: float = 0.0

    def signed_distance(self, x: np.ndarray, y: np.ndarray):
        vx, vy = x - self.cx, y - self.cy
        r = np.hypot(vx, vy)
        r = np.where(r == 0, 1e-9, r)
        return r - self.radius, vx / r, vy / r
