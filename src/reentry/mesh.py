"""gmsh mesh generation for the 2D cases -> SU2 format.

Two slices of the same hull:
  side   the 50 m stadium seen from the side, axis at angle of attack alpha.
         In 2D planar this is an infinitely wide slab, so its windward face is
         flat. Use it for the end caps and, later, the flaps.
  cross  the hull cross-section normal to the axis: a 4.5 m circle in the
         crossflow V sin(alpha). This is the slice the swept-cylinder
         correlation describes (validation target 3).

The side slice is a hybrid mesh: structured quad boundary layer on the hull (first-cell
height drives q_wall accuracy) plus unstructured triangles out to a farfield box.

The cross slice is an O-grid of quads carried through the shock layer, then triangles.
Until 2026-12-28 it used the side slice's recipe, and the triangles began 0.31 m off the
wall with 0.5-11.5 m cells, leaving two cells where the bow shock has to stand. Now the
quads go wall -> graded at bl_ratio -> uniform at shock_size out to shock_reach -> graded
again until they are as long as they are wide, so the triangles start at a matching size.
Quads aligned with the shock also keep triangle-edge noise out of the stagnation-line q_w.
See ogrid_layers for the radial distribution.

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


def ogrid_layers(
    first_cell: float, bl_ratio: float, shock_size: float, shock_reach: float,
    outer_size: float,
) -> list[tuple[float, float, int]]:
    """Radial zones of the O-grid as (first cell [m], growth ratio, number of cells).

    1. boundary layer: first_cell growing until the next cell would be shock_size
    2. shock layer: uniform shock_size out to at least shock_reach from the wall
    3. blend: growing from shock_size to outer_size, the tangential spacing there

    The cell count in zones 1 and 3 is rounded up and the ratio lowered to fit, so no
    ratio exceeds bl_ratio, including across the joins between zones.
    """
    if not first_cell < shock_size:
        raise ValueError("first_cell must be smaller than shock_size")
    n1 = math.ceil(math.log(shock_size / first_cell) / math.log(bl_ratio))
    r1 = (shock_size / first_cell) ** (1 / n1)
    t1 = first_cell * (r1**n1 - 1) / (r1 - 1)
    n2 = max(1, math.ceil((shock_reach - t1) / shock_size))
    zones = [(first_cell, r1, n1), (shock_size, 1.0, n2)]
    if outer_size > shock_size:
        n3 = math.ceil(math.log(outer_size / shock_size) / math.log(bl_ratio))
        r3 = (outer_size / shock_size) ** (1 / n3)
        zones.append((shock_size * r3, r3, n3))
    return zones


def zone_thickness(zone: tuple[float, float, int]) -> float:
    h, r, n = zone
    return n * h if r == 1.0 else h * (r**n - 1) / (r - 1)


def _build_cross(gmsh, body: Stadium, box, first_cell, bl_ratio, wall_size, far_size,
                 shock_size, shock_reach) -> None:
    """O-grid around the circle plus triangles to the farfield box (current gmsh model)."""
    geo = gmsh.model.geo
    x0, y0, x1, y1 = box
    R = body.radius
    # Four arcs split at 0/90/180/270 deg, so there is always a wall node at the
    # stagnation point (-R, 0) and a line of nodes along the stagnation ray.
    n_arc = math.ceil(2 * math.pi * R / wall_size / 4)
    dtheta = math.pi / 2 / n_arc
    # Blend until the cells are as tall as they are wide where the blend starts. Matching
    # the width at the blend's own outer edge would chase it: that width grows with radius.
    zones = ogrid_layers(first_cell, bl_ratio, shock_size, shock_reach,
                         (R + shock_reach) * dtheta)
    radii = [R]
    for z in zones:
        radii.append(radii[-1] + zone_thickness(z))
    if not (x0 < body.cx - radii[-1] and body.cx + radii[-1] < x1
            and y0 < body.cy - radii[-1] and body.cy + radii[-1] < y1):
        raise ValueError(f"O-grid radius {radii[-1]:.2f} m does not fit in the farfield box")
    outer = radii[-1] * dtheta  # tangential spacing on the last ring, where triangles start

    c = geo.addPoint(body.cx, body.cy, 0)
    unit = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    pts = [[geo.addPoint(body.cx + r * u, body.cy + r * v, 0) for u, v in unit] for r in radii]
    arcs = [[geo.addCircleArc(ring[k], c, ring[(k + 1) % 4]) for k in range(4)] for ring in pts]
    quads = []
    for j, (_, ratio, n) in enumerate(zones):
        spokes = [geo.addLine(pts[j][k], pts[j + 1][k]) for k in range(4)]
        for s in spokes:
            geo.mesh.setTransfiniteCurve(s, n + 1, "Progression", ratio)
        for k in range(4):
            loop = geo.addCurveLoop([arcs[j][k], spokes[(k + 1) % 4], -arcs[j + 1][k], -spokes[k]])
            sf = geo.addPlaneSurface([loop])
            geo.mesh.setTransfiniteSurface(sf)
            geo.mesh.setRecombine(2, sf)
            quads.append(sf)
    for ring in arcs:
        for a in ring:
            geo.mesh.setTransfiniteCurve(a, n_arc + 1)

    corners = [geo.addPoint(x, y, 0) for x, y in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))]
    far = [geo.addLine(corners[k], corners[(k + 1) % 4]) for k in range(4)]
    outside = geo.addPlaneSurface([geo.addCurveLoop(far), geo.addCurveLoop(arcs[-1])])
    geo.synchronize()

    gmsh.model.addPhysicalGroup(1, arcs[0], name="wall")
    gmsh.model.addPhysicalGroup(1, far, name="farfield")
    gmsh.model.addPhysicalGroup(2, [*quads, outside], name="fluid")

    # Triangles start at the ring's spacing and grow by (ratio - 1) per metre of distance.
    f = gmsh.model.mesh.field
    dist = f.add("Distance")
    f.setNumbers(dist, "CurvesList", arcs[-1])
    f.setNumber(dist, "Sampling", 400)
    thr = f.add("Threshold")
    f.setNumber(thr, "InField", dist)
    f.setNumber(thr, "SizeMin", outer)
    f.setNumber(thr, "SizeMax", max(far_size, outer))
    f.setNumber(thr, "DistMin", 0.0)
    f.setNumber(thr, "DistMax", max(far_size - outer, 1e-6) / (bl_ratio - 1))
    f.setAsBackgroundMesh(thr)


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
    shock_size: float = 0.04,
    shock_reach: float = 5.0,
    gui: bool = False,
) -> Path:
    """Write an SU2 mesh with markers `wall` and `farfield`.

    first_cell 3e-6 m gives a wall cell Reynolds number of about 1 at the default
    peak-heating point (see correlations.wall_cell_reynolds); recompute it for other
    trajectory points.

    shock_reach is where the refined band ends, at every angle. The shock stands under 1 m off
    the nose but about 4.2 m off the wall at 90 deg (coarse to fine runs, 2026-12-28), and a
    2.5 m band lost it near 73 deg. 5.0 m covers Billig's shape at 90 deg for a 1.23 m
    standoff (4.83 m); check_mesh.py gates it.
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
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    if section == "cross":
        _build_cross(gmsh, body, (x0, y0, x1, y1), first_cell, bl_ratio, wall_size,
                     far_size, shock_size, shock_reach)
    else:
        _build_side(gmsh, body, (x0, y0, x1, y1), first_cell, bl_ratio, bl_thickness,
                    wall_size, far_size)
    gmsh.model.mesh.generate(2)
    gmsh.write(str(out))
    if gui:
        gmsh.fltk.run()
    gmsh.finalize()
    return out


def _build_side(gmsh, body: Stadium, box, first_cell, bl_ratio, bl_thickness, wall_size,
                far_size) -> None:
    """Stadium at angle of attack: quad boundary layer, then triangles (current model)."""
    x0, y0, x1, y1 = box
    occ = gmsh.model.occ
    L, R = body.length, body.radius
    # Exact stadium: rectangle plus two end disks, fused, then rotated to the AoA.
    h = L / 2 - R
    rect = occ.addRectangle(body.cx - h, body.cy - R, 0, 2 * h, 2 * R)
    d1 = occ.addDisk(body.cx - h, body.cy, 0, R, R)
    d2 = occ.addDisk(body.cx + h, body.cy, 0, R, R)
    ship, _ = occ.fuse([(2, rect)], [(2, d1), (2, d2)])
    occ.synchronize()
    occ.removeAllDuplicates()
    occ.rotate(ship, body.cx, body.cy, 0, 0, 0, 1, math.radians(body.alpha_deg))

    rect = occ.addRectangle(x0, y0, 0, x1 - x0, y1 - y0)
    fluid, _ = occ.cut([(2, rect)], ship)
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
