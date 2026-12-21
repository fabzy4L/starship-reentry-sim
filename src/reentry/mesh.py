"""gmsh mesh generation for the 2D cases -> SU2 format.

Two slices of the same hull:
  side   the 50 m stadium seen from the side, axis at angle of attack alpha.
         In 2D planar this is an infinitely wide slab, so its windward face is
         flat. Use it for the end caps and, later, the flaps.
  cross  the hull cross-section normal to the axis: a 4.5 m circle in the
         crossflow V sin(alpha). This is the slice the swept-cylinder
         correlation describes (validation target 3).

Hybrid mesh: structured quad boundary layer on the hull (first-cell height
drives q_wall accuracy) plus unstructured triangles out to a farfield box.

gmsh is imported lazily so the rest of the package works without it.
"""
from __future__ import annotations

import math
from pathlib import Path

from .geometry import Stadium

# Default farfield boxes (x0, y0, x1, y1) [m]. The side box is tall enough that the
# bow shock from a 50 m body leaves through the downstream edge, not the top and bottom
# (shock angle approaches the Mach angle, ~2.6 deg at M 22, only far downstream).
FARFIELD = {
    "side": (-40.0, -110.0, 140.0, 110.0),
    "cross": (-20.0, -45.0, 60.0, 45.0),
}


def build_mesh(
    out: str | Path = "cfd/su2/mesh_starship_2d.su2",
    body: Stadium | None = None,
    section: str = "side",
    farfield: tuple[float, float, float, float] | None = None,
    first_cell: float = 3e-6,
    bl_ratio: float = 1.15,
    bl_thickness: float = 0.4,
    wall_size: float = 0.15,
    far_size: float = 4.0,
    gui: bool = False,
) -> Path:
    """Write an SU2 mesh with markers `wall` and `farfield`.

    first_cell 3e-6 m gives a wall cell Reynolds number of about 1 at the default
    peak-heating point (see correlations.wall_cell_reynolds); recompute it for other
    trajectory points.
    """
    import gmsh  # noqa: PLC0415  (optional dependency)

    if section not in FARFIELD:
        raise ValueError("section must be 'side' or 'cross'")
    body = body or Stadium()
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    x0, y0, x1, y1 = farfield or FARFIELD[section]

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(f"starship_2d_{section}")
    occ = gmsh.model.occ

    L, R = body.length, body.radius
    if section == "cross":
        ship = [(2, occ.addDisk(body.cx, body.cy, 0, R, R))]
    else:
        # Exact stadium: rectangle plus two end disks, fused, then rotated to the AoA.
        h = L / 2 - R
        rect = occ.addRectangle(body.cx - h, body.cy - R, 0, 2 * h, 2 * R)
        d1 = occ.addDisk(body.cx - h, body.cy, 0, R, R)
        d2 = occ.addDisk(body.cx + h, body.cy, 0, R, R)
        ship, _ = occ.fuse([(2, rect)], [(2, d1), (2, d2)])
        occ.synchronize()
        occ.removeAllDuplicates()
        occ.rotate(ship, body.cx, body.cy, 0, 0, 0, 1, math.radians(body.alpha_deg))

    box = occ.addRectangle(x0, y0, 0, x1 - x0, y1 - y0)
    fluid, _ = occ.cut([(2, box)], ship)
    occ.synchronize()

    surf = fluid[0][1]
    curves = [c[1] for c in gmsh.model.getBoundary([(2, surf)], oriented=False)]
    # Farfield curves are the 4 straight box edges; everything else is the hull.
    far, wall = [], []
    for c in curves:
        xmin, ymin, _, xmax, ymax, _ = gmsh.model.getBoundingBox(1, c)
        on_box = (abs(xmin - x0) < 1e-6 and abs(xmax - x0) < 1e-6) or \
                 (abs(xmin - x1) < 1e-6 and abs(xmax - x1) < 1e-6) or \
                 (abs(ymin - y0) < 1e-6 and abs(ymax - y0) < 1e-6) or \
                 (abs(ymin - y1) < 1e-6 and abs(ymax - y1) < 1e-6)
        (far if on_box else wall).append(c)

    gmsh.model.addPhysicalGroup(1, wall, name="wall")
    gmsh.model.addPhysicalGroup(1, far, name="farfield")
    gmsh.model.addPhysicalGroup(2, [surf], name="fluid")

    f = gmsh.model.mesh.field
    bl = f.add("BoundaryLayer")
    f.setNumbers(bl, "CurvesList", wall)
    f.setNumber(bl, "Size", first_cell)
    f.setNumber(bl, "Ratio", bl_ratio)
    f.setNumber(bl, "Thickness", bl_thickness)
    f.setNumber(bl, "Quads", 1)
    f.setAsBoundaryLayer(bl)

    dist = f.add("Distance")
    f.setNumbers(dist, "CurvesList", wall)
    f.setNumber(dist, "Sampling", 400)
    thr = f.add("Threshold")
    f.setNumber(thr, "InField", dist)
    f.setNumber(thr, "SizeMin", wall_size)
    f.setNumber(thr, "SizeMax", far_size)
    f.setNumber(thr, "DistMin", 0.5)
    f.setNumber(thr, "DistMax", 40.0)
    f.setAsBackgroundMesh(thr)

    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.model.mesh.generate(2)
    gmsh.write(str(out))
    if gui:
        gmsh.fltk.run()
    gmsh.finalize()
    return out
