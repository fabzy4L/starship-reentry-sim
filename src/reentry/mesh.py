"""gmsh mesh generation for the 2D side-view cross-section -> SU2 format.

Hybrid mesh: structured quad boundary layer on the hull (needed for
heat-flux resolution; first-cell height drives q_wall accuracy) plus
unstructured triangles out to a farfield box.

gmsh is imported lazily so the rest of the package works without it.
"""
from __future__ import annotations

from pathlib import Path

from .geometry import Stadium


def build_mesh(
    out: str | Path = "cfd/su2/mesh_starship_2d.su2",
    body: Stadium | None = None,
    farfield: tuple[float, float, float, float] = (-40.0, -45.0, 120.0, 45.0),
    first_cell: float = 1e-5,
    bl_ratio: float = 1.15,
    bl_thickness: float = 0.4,
    wall_size: float = 0.15,
    far_size: float = 4.0,
    gui: bool = False,
) -> Path:
    import gmsh  # noqa: PLC0415  (optional dependency)

    body = body or Stadium()
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)

    gmsh.initialize()
    gmsh.model.add("starship_2d")
    occ = gmsh.model.occ

    # Stadium = rectangle with fully rounded corners, then rotate to AoA.
    L, R = body.length, body.radius
    ship = occ.addRectangle(body.cx - L / 2, body.cy - R, 0, L, 2 * R, roundedRadius=R * 0.999)
    occ.rotate([(2, ship)], body.cx, body.cy, 0, 0, 0, 1, __import__("math").radians(body.alpha_deg))

    x0, y0, x1, y1 = farfield
    box = occ.addRectangle(x0, y0, 0, x1 - x0, y1 - y0)
    fluid, _ = occ.cut([(2, box)], [(2, ship)])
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
