"""Render the surrogate temperature field with body-fitted O-grid overlay."""
from __future__ import annotations

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import PowerNorm

from reentry.field import standoff, temperature_field, wall_temperature
from reentry.geometry import Stadium


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--alpha", type=float, default=65.0)
    ap.add_argument("--out", default="out/field.png")
    ap.add_argument("--res", type=float, default=0.15, help="grid spacing [m]")
    args = ap.parse_args()

    body = Stadium(cx=12.0, alpha_deg=args.alpha)
    xs = np.arange(-25, 65, args.res)
    ys = np.arange(-30, 30, args.res)
    X, Y = np.meshgrid(xs, ys)
    T = temperature_field(body, X, Y)

    fig, ax = plt.subplots(figsize=(10, 6.8), dpi=150)
    im = ax.pcolormesh(X, Y, T, cmap="turbo", norm=PowerNorm(0.6, 300, 7000), shading="auto")
    fig.colorbar(im, ax=ax, label="Gas temperature [K]")

    for o in [0, 0.2, 0.48, 0.87, 1.42, 2.19, 3.27, 4.78, 6.9, 9.85]:
        p = body.outline(o)
        ax.plot(p[:, 0], p[:, 1], color="w", lw=0.3, alpha=0.4)

    pts, tw = wall_temperature(body)
    ax.scatter(pts[:, 0], pts[:, 1], c=tw, cmap="turbo", norm=PowerNorm(0.6, 300, 7000), s=6, zorder=3)
    ax.fill(*body.outline().T, color="#3c3e42", zorder=2)

    # Bow shock line on the windward side
    p = body.outline(1e-3)
    _, nx, ny = body.signed_distance(p[:, 0], p[:, 1])
    c = -nx
    m = c > 0.08
    dl = standoff(c)
    sx, sy = p[:, 0] + nx * dl, p[:, 1] + ny * dl
    ax.plot(np.where(m, sx, np.nan), np.where(m, sy, np.nan), "w--", lw=1.2)

    ax.set_aspect("equal")
    ax.set_xlabel("x [m] (freestream +x)")
    ax.set_ylabel("y [m]")
    ax.set_title(f"Surrogate temperature field, alpha = {args.alpha:.0f} deg (not a CFD solution)")
    import os
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    fig.savefig(args.out, bbox_inches="tight")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
