"""Write the HEG cylinder validation case: two configs and, with --mesh, the grid (needs gmsh).

    python scripts/make_heg_case.py --mesh --scale 1
    python scripts/check_mesh.py cfd/su2/heg/mesh_heg.su2 --case heg
    python scripts/init_shock_layer.py cfd/su2/heg/mesh_heg.su2 cfd/su2/heg/heg_s1.cfg \\
        --standoff 0.012 --out cfd/su2/heg/init_heg.csv

Runs nothing. See reentry.heg for the conditions, their sources and the values to compare with.
"""
import argparse
from pathlib import Path

from reentry import heg

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--outdir", default="cfd/su2/heg")
ap.add_argument("--scale", type=float, default=1.0, help="2 = coarse, 1 = medium, 0.5 = fine")
ap.add_argument("--mesh", action="store_true", help="also build mesh_heg.su2")
a = ap.parse_args()

for p in heg.write_case(a.outdir):
    print(p)
fs = heg.freestream()
print(f"V = {heg.V_INF:.0f} m/s, M = {fs['mach']:.3f} (frozen gamma {fs['gamma']:.4f}), p = {fs['p']:.1f} Pa")
if a.mesh:
    from reentry.mesh import build_mesh

    print(build_mesh(Path(a.outdir) / "mesh_heg.su2", **heg.mesh_args(a.scale)))
