"""Generate the 2D hybrid mesh for SU2 (requires gmsh)."""
import argparse

from reentry.geometry import Stadium
from reentry.mesh import build_mesh

ap = argparse.ArgumentParser()
ap.add_argument("--alpha", type=float, default=65.0)
ap.add_argument("--first-cell", type=float, default=1e-5)
ap.add_argument("--gui", action="store_true")
a = ap.parse_args()
print(build_mesh(body=Stadium(alpha_deg=a.alpha), first_cell=a.first_cell, gui=a.gui))
