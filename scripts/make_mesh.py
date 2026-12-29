"""Generate a 2D hybrid mesh for SU2 (requires gmsh).

--section side   the stadium seen from the side, at angle of attack alpha
--section cross  the hull cross-section (a circle), for the swept-cylinder check
"""
import argparse

from reentry.geometry import Stadium
from reentry.mesh import build_mesh

ap = argparse.ArgumentParser()
ap.add_argument("--section", choices=("side", "cross"), default="side")
ap.add_argument("--alpha", type=float, default=65.0)
ap.add_argument("--first-cell", type=float, default=3e-6)
ap.add_argument("--scale", type=float, default=1.0,
                help="multiply wall, shock-layer and far sizes (2 = coarse, 0.5 = fine) for a grid "
                     "study. The first cell shrinks with it but is never raised above "
                     "--first-cell, which is already near the wall cell Reynolds gate")
ap.add_argument("--shock-reach", type=float, default=5.0,
                help="cross slice: how far off the wall [m] the refined shock band extends")
ap.add_argument("--out", default=None)
ap.add_argument("--gui", action="store_true")
a = ap.parse_args()
out = a.out or f"cfd/su2/mesh_starship_2d_{a.section}.su2"
print(build_mesh(out, body=Stadium(alpha_deg=a.alpha), section=a.section,
                 first_cell=a.first_cell * min(a.scale, 1.0), wall_size=0.15 * a.scale,
                 shock_size=0.04 * a.scale, shock_reach=a.shock_reach,
                 far_size=4.0 * a.scale, gui=a.gui))
