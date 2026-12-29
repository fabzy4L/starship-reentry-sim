"""Postprocess SU2 NEMO PARAVIEW volume files (`vol_solution.vtu`) for validation target 3.

Reads one or more SU2 run directories (or `.vtu` files), measures the bow-shock standoff
distance on the stagnation line and the stagnation-line wall heat flux, and prints a
comparison table against the target-3 correlation values in CLAUDE.md:
  * shock standoff: 0.88-1.23 m (Billig 1967 cylinder at M sin(65 deg) = 20.12,
    perfect-gas 1.76 m with 30-50 % real-gas thinning)
  * unswept-cylinder stagnation heat flux: 0.196 MW/m^2 (Sutton-Graves 1971 sphere
    with Fay-Riddell 1958 1/sqrt(2) cylinder scaling at crossflow V sin(65 deg))

Why `vol_solution.vtu` instead of `surface.csv`:
  Under SU2 NEMO (`SU2_NONEQ`, 5-species air, two-temperature Park model), `SURFACE_CSV`
  ignores `VOLUME_OUTPUT` and emits conservative variables only. `Heat_Flux`, `Y_Plus`,
  `Skin_Friction_Coefficient`, and `Temperature_tr`/`_ve` are written to the PARAVIEW
  volume file (verified against SU2 v8.6.0 in `reentry.su2_case`).

Two readings that look like checks and are not (found 2026-12-28 on the O-grid runs):
  * SU2 v8.6.0 writes `Y_Plus` as zeros everywhere in this NEMO case. An all-zero array is
    treated as missing, and y+ is computed from the solution instead (`wall_y_plus`).
  * `maxHF` in `history.csv` is not the stagnation value, nor any point on the wall. It is
    (sum of q^8)^(1/8) over the wall nodes, checked on three finished runs, so it sits above
    the hottest node and grows with the node count. It read 0.17-0.19 MW/m^2 in runs whose
    stagnation q_w was 0.08, which is not agreement with the 0.196 target. The table prints
    the hottest wall node and its angle instead.

Where q_w is sampled: the wall node nearest (cx - R, cy). The current cross-section meshes
have a node exactly there at every scale; the grids before 2026-12-28 did not, and their
sample point moved with refinement (1.89, 0.95 and 0.48 deg off at scales 2, 1 and 0.5).

VTU reader:
  Prefers `meshio` (optional dependency: `pip install -e ".[post]"`) when available;
  otherwise parses uncompressed VTK XML `UnstructuredGrid` files with `AppendedData
  encoding="raw"` directly per the VTK XML File Formats specification (Kitware).

Shock location definition (and why):
  For the 2D cross-section slice (a 4.5 m circle centered at the origin, freestream in
  +x), the stagnation line is y = 0 upstream of the body (x < 0). The script samples
  `Temperature_tr` on every 2D mesh edge crossing y = 0 by P1 linear interpolation
  (exact for linear triangles/quads and insensitive to high-aspect-ratio boundary-layer
  quads). Marching in +x from the freestream (`T_inf`) to the post-shock peak
  (`T_peak = max(Temperature_tr)`), the bow shock `x_shock` is defined as the first
  crossing of the half-rise temperature `0.5 * (T_inf + T_peak)`, linearly interpolated
  between the bracketing edge crossings. Standoff is `x_wall - x_shock` with
  `x_wall = cx - R` (-4.5 m).

  `Temperature_tr` is preferred over total density because in two-temperature
  dissociating air `Temperature_tr` jumps immediately at the shock front to a frozen
  peak and then relaxes downward toward the cooler isothermal wall (1,500 K), isolating
  the shock on the rising segment upstream of `argmax(Temperature_tr)`. Total density
  continues rising through the dissociating shock layer and spikes sharply inside the
  cold thermal boundary layer (near-constant pressure, falling T), which would bias a
  global density-peak or max-gradient detector toward the wall. When `--shock-field
  Density` is selected explicitly, the near-wall layer (`x > x_wall - 0.05 R`) is
  excluded when finding the post-shock density level.

Units:
  SI everywhere in code (`Heat_Flux` in W/m^2, lengths in m, temperatures in K);
  heat flux is converted to MW/m^2 in printed reports and plots.

Sources:
  * Billig, F. S. (1967), "Shock-Wave Shapes Around Spherical- and Cylindrical-Nosed
    Bodies," J. Spacecraft Rockets 4(6), 822-823.
  * Sutton, K. & Graves, R. A. (1971), "A General Stagnation-Point Convective-Heating
    Equation for Arbitrary Gas Mixtures," NASA TR R-376.
  * Fay, J. A. & Riddell, F. R. (1958), "Theory of Stagnation Point Heat Transfer in
    Dissociated Air," J. Aeronaut. Sci. 25(2), 73-85.
  * Maier, W. T. et al. (2021), "SU2-NEMO: An Open-Source Framework for High-Mach
    Nonequilibrium Multi-Species Flows," Aerospace 8(7), 193.
  * Kitware, VTK XML File Formats (`UnstructuredGrid`, `AppendedData encoding="raw"`).
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import numpy as np

# Default cross-section geometry and CLAUDE.md validation target 3 references.
# Vehicle parameters behind these targets are assumptions, not SpaceX data.
DEFAULT_RADIUS_M = 4.5
DEFAULT_CENTER_M = (0.0, 0.0)
TARGET_STANDOFF_BAND_M = (0.88, 1.23)  # m, Billig with 30-50 % real-gas thinning
TARGET_QW_W_M2 = 0.196e6  # W/m^2 (0.196 MW/m^2), unswept cylinder at V sin(65 deg)
HULL_NOTES = (
    "Validation targets (CLAUDE.md target 3, 2D cross-section at peak heating):",
    "  Shock standoff : 0.88-1.23 m (Billig cylinder with 30-50 % real-gas thinning)",
    "  Stagnation q_w : 0.196 MW/m^2 (unswept cylinder at crossflow V sin 65 deg)",
    "  Vehicle parameters behind these targets are assumptions, not SpaceX data.",
)


def heg_targets() -> dict:
    """Radius, reference values and header for the HEG cylinder (validation target 2)."""
    from reentry import heg  # noqa: PLC0415  (only this case needs the package)

    lo, hi = heg.PUBLISHED_CFD_STANDOFF, heg.MEASURED_STANDOFF
    return {
        "radius": heg.RADIUS, "standoff_band_m": (lo, hi), "target_qw_w_m2": heg.MEASURED_QW[0],
        "notes": (
            "HEG cylinder, condition I (CLAUDE.md target 2, sources in reentry.heg):",
            f"  Shock standoff : {hi * 1e3:.1f} mm measured, {lo * 1e3:.1f} mm in published CFD",
            f"  Stagnation q_w : {heg.MEASURED_QW[0] / 1e6:.2f}-{heg.MEASURED_QW[1] / 1e6:.2f} MW/m^2 "
            f"measured; published non-catalytic CFD {heg.PUBLISHED_NONCATALYTIC_QW[0] / 1e6:.2f}-"
            f"{heg.PUBLISHED_NONCATALYTIC_QW[1] / 1e6:.2f} (SU2-NEMO {heg.PUBLISHED_SU2_QW / 1e6:.2f})",
            f"  Stagnation p   : {heg.MEASURED_P0 / 1e3:.1f} kPa measured",
        ),
    }

_VTK_DTYPES: dict[str, str] = {
    "Int8": "i1",
    "UInt8": "u1",
    "Int16": "i2",
    "UInt16": "u2",
    "Int32": "i4",
    "UInt32": "u4",
    "Int64": "i8",
    "UInt64": "u8",
    "Float32": "f4",
    "Float64": "f8",
}

# Fixed-vertex VTK cell types mapped to meshio cell-type names and vertex counts.
_VTK_CELL_TYPES: dict[int, tuple[str, int]] = {
    1: ("vertex", 1),
    3: ("line", 2),
    5: ("triangle", 3),
    9: ("quad", 4),
    10: ("tetra", 4),
    12: ("hexahedron", 8),
    13: ("wedge", 6),
    14: ("pyramid", 5),
}


@dataclass
class VTUData:
    """Point coordinates, point arrays, and cell connectivity from a `.vtu` file."""

    points: np.ndarray
    point_data: dict[str, np.ndarray]
    cells: list[tuple[str, np.ndarray]]
    n_cells: int


@dataclass
class ShockResult:
    """Bow-shock location measured along the stagnation line."""

    standoff_m: float
    x_shock_m: float
    x_wall_m: float
    shock_width_m: float
    field_name: str
    field_inf: float
    field_peak: float


@dataclass
class WallStagnationResult:
    """Wall heat flux and diagnostics at the wall node nearest the stagnation point."""

    q_w_w_m2: float
    node_index: int
    x_m: float
    y_m: float
    dist_to_stag_m: float
    y_plus: float | None  # SU2's value at that node; None if SU2 wrote only zeros
    y_plus_max: float | None = None  # largest y+ on the wall, from wall_y_plus
    q_peak_w_m2: float | None = None  # hottest wall node, which need not be stagnation
    q_peak_deg: float | None = None  # its angle from the stagnation point


@dataclass
class RunResult:
    """Postprocessing summary for one SU2 run directory or `.vtu` file."""

    label: str
    path: Path
    n_cells: int | None = None
    iteration: int | None = None
    rms_rho0: float | None = None
    shock: ShockResult | None = None
    wall: WallStagnationResult | None = None
    error: str | None = None


def _read_data_array(
    elem: ET.Element,
    appended_buf: bytes | None,
    appended_encoding: str | None,
    endian: str,
    header_dtype: np.dtype,
) -> np.ndarray:
    """Decode one VTK XML `<DataArray>` element (raw appended binary or ASCII)."""
    vtk_type = elem.attrib["type"]
    if vtk_type not in _VTK_DTYPES:
        raise ValueError(f"Unsupported VTK DataArray type: {vtk_type!r}")
    dtype = np.dtype(endian + _VTK_DTYPES[vtk_type])
    ncomp = int(elem.attrib.get("NumberOfComponents", "1"))
    if ncomp < 1:
        raise ValueError(f"Invalid NumberOfComponents: {ncomp}")
    fmt = elem.attrib.get("format", "ascii").strip().lower()
    name = elem.attrib.get("Name", "<unnamed>")

    if fmt == "appended":
        if appended_buf is None:
            raise ValueError(f"DataArray {name!r} uses format='appended' without <AppendedData>")
        if appended_encoding != "raw":
            raise NotImplementedError(
                f"AppendedData encoding={appended_encoding!r} is not supported by the built-in "
                "reader; install optional dependency meshio (`pip install -e '.[post]'`)."
            )
        offset = int(elem.attrib["offset"])
        hdr_size = header_dtype.itemsize
        if offset < 0 or offset + hdr_size > len(appended_buf):
            raise ValueError(
                f"Truncated VTU: array {name!r} header at offset {offset} exceeds "
                f"AppendedData length {len(appended_buf)}"
            )
        nbytes = int(np.frombuffer(appended_buf, dtype=header_dtype, count=1, offset=offset)[0])
        data_start = offset + hdr_size
        data_end = data_start + nbytes
        if data_end > len(appended_buf):
            raise ValueError(
                f"Truncated VTU: array {name!r} needs {nbytes} bytes at offset {data_start}, "
                f"only {len(appended_buf) - data_start} available"
            )
        if nbytes % dtype.itemsize != 0:
            raise ValueError(
                f"Array {name!r} byte length {nbytes} is not divisible by {dtype.itemsize}"
            )
        arr = np.frombuffer(
            appended_buf, dtype=dtype, count=nbytes // dtype.itemsize, offset=data_start
        ).copy()
    elif fmt == "ascii":
        text = (elem.text or "").strip()
        arr = np.fromstring(text, dtype=dtype, sep=" ") if text else np.empty(0, dtype=dtype)
    else:
        raise NotImplementedError(
            f"DataArray format={fmt!r} is not supported by the built-in reader; "
            "install optional dependency meshio (`pip install -e '.[post]'`)."
        )

    if ncomp > 1:
        if arr.size % ncomp != 0:
            raise ValueError(
                f"Array {name!r} element count {arr.size} is not divisible by "
                f"NumberOfComponents={ncomp}"
            )
        arr = arr.reshape(-1, ncomp)
    return arr


def _unpack_vtk_cells(
    connectivity: np.ndarray,
    offsets: np.ndarray,
    types: np.ndarray,
    n_cells: int,
) -> list[tuple[str, np.ndarray]]:
    """Group VTK unstructured cells by type into `(type_name, (m, k) int64)` blocks."""
    conn = np.asarray(connectivity, dtype=np.int64)
    offs = np.asarray(offsets, dtype=np.int64)
    tarr = np.asarray(types, dtype=np.uint8)
    if offs.shape != (n_cells,) or tarr.shape != (n_cells,):
        raise ValueError(
            f"Cells offsets/types shape mismatch: offsets={offs.shape}, types={tarr.shape}, "
            f"expected ({n_cells},)"
        )
    if n_cells == 0:
        return []
    starts = np.empty(n_cells, dtype=np.int64)
    starts[0] = 0
    starts[1:] = offs[:-1]
    counts = offs - starts
    if np.any(counts <= 0) or int(offs[-1]) > conn.size:
        raise ValueError("Malformed or truncated VTU cell offsets/connectivity")

    blocks: list[tuple[str, np.ndarray]] = []
    for code in np.unique(tarr):
        info = _VTK_CELL_TYPES.get(int(code))
        if info is None:
            continue
        name, nverts = info
        mask = tarr == code
        if not np.all(counts[mask] == nverts):
            raise ValueError(f"VTK cell type {int(code)} ({name}) has unexpected vertex count")
        idx = starts[mask, None] + np.arange(nverts, dtype=np.int64)[None, :]
        blocks.append((name, conn[idx]))
    return blocks


def read_vtu_builtin(path: str | Path) -> VTUData:
    """Read an uncompressed VTK XML UnstructuredGrid `.vtu` file without meshio.

    Follows the VTK XML File Formats specification for `<AppendedData encoding="raw">`:
    the XML header precedes `<AppendedData>`, and raw binary arrays start immediately
    after the first `_` marker inside `<AppendedData>`, each prefixed by a single
    `header_type` (`UInt32` or `UInt64`) byte-length integer at its declared `offset`.
    """
    raw = Path(path).read_bytes()
    app_start = raw.find(b"<AppendedData")
    appended_buf: bytes | None = None
    if app_start != -1:
        tag_end = raw.find(b">", app_start)
        if tag_end == -1:
            raise ValueError("Malformed VTU: unclosed <AppendedData> start tag")
        app_end = raw.rfind(b"</AppendedData>")
        if app_end == -1 or app_end <= tag_end:
            raise ValueError("Malformed or truncated VTU: missing </AppendedData>")
        underscore = raw.find(b"_", tag_end + 1, app_end)
        if underscore == -1:
            raise ValueError("Malformed VTU: missing '_' marker inside <AppendedData>")
        appended_buf = raw[underscore + 1 : app_end]
        xml_bytes = raw[: tag_end + 1] + raw[app_end:]
    else:
        xml_bytes = raw

    root = ET.fromstring(xml_bytes)
    if root.tag != "VTKFile":
        raise ValueError(f"Expected <VTKFile> root element, got <{root.tag}>")
    if root.attrib.get("type") != "UnstructuredGrid":
        raise ValueError(f"Expected UnstructuredGrid VTU, got {root.attrib.get('type')!r}")
    compressor = root.attrib.get("compressor", "").strip()
    if compressor:
        raise NotImplementedError(
            f"Compressed VTK XML ({compressor}) is not supported by the built-in reader; "
            "install optional dependency meshio (`pip install -e '.[post]'`)."
        )

    byte_order = root.attrib.get("byte_order", "LittleEndian")
    if byte_order == "LittleEndian":
        endian = "<"
    elif byte_order == "BigEndian":
        endian = ">"
    else:
        raise ValueError(f"Unsupported VTK byte_order: {byte_order!r}")

    header_type = root.attrib.get("header_type", "UInt32")
    if header_type not in ("UInt32", "UInt64"):
        raise ValueError(f"Unsupported VTK header_type: {header_type!r}")
    header_dtype = np.dtype(endian + _VTK_DTYPES[header_type])

    app_elem = root.find("AppendedData")
    appended_encoding = (
        app_elem.attrib.get("encoding", "base64").strip().lower()
        if app_elem is not None
        else None
    )

    grid = root.find("UnstructuredGrid")
    if grid is None:
        raise ValueError("Missing <UnstructuredGrid> element")
    pieces = grid.findall("Piece")
    if len(pieces) == 0:
        raise ValueError("Missing <Piece> element in <UnstructuredGrid>")
    if len(pieces) > 1:
        raise NotImplementedError(
            "Multi-piece VTU is not supported by the built-in reader; "
            "install optional dependency meshio (`pip install -e '.[post]'`)."
        )
    piece = pieces[0]
    n_points = int(piece.attrib["NumberOfPoints"])
    n_cells = int(piece.attrib["NumberOfCells"])

    pts_elem = piece.find("Points/DataArray")
    if pts_elem is None:
        raise ValueError("Missing <Points><DataArray> element")
    points = _read_data_array(
        pts_elem, appended_buf, appended_encoding, endian, header_dtype
    ).astype(np.float64, copy=False)
    if points.ndim != 2 or points.shape[0] != n_points or points.shape[1] < 2:
        raise ValueError(f"Expected ({n_points}, >=2) points array, got {points.shape}")

    cells_elem = piece.find("Cells")
    cell_blocks: list[tuple[str, np.ndarray]] = []
    if cells_elem is not None and n_cells > 0:
        cell_arrays = {
            da.attrib["Name"]: _read_data_array(
                da, appended_buf, appended_encoding, endian, header_dtype
            )
            for da in cells_elem.findall("DataArray")
            if "Name" in da.attrib
        }
        if {"connectivity", "offsets", "types"} <= cell_arrays.keys():
            cell_blocks = _unpack_vtk_cells(
                cell_arrays["connectivity"],
                cell_arrays["offsets"],
                cell_arrays["types"],
                n_cells,
            )

    pd_elem = piece.find("PointData")
    point_data: dict[str, np.ndarray] = {}
    if pd_elem is not None:
        for da in pd_elem.findall("DataArray"):
            name = da.attrib.get("Name")
            if not name:
                continue
            arr = _read_data_array(da, appended_buf, appended_encoding, endian, header_dtype)
            if arr.shape[0] != n_points:
                raise ValueError(
                    f"PointData array {name!r} has length {arr.shape[0]}, expected {n_points}"
                )
            point_data[name] = arr

    return VTUData(points=points, point_data=point_data, cells=cell_blocks, n_cells=n_cells)


def read_vtu_meshio(path: str | Path) -> VTUData:
    """Read a `.vtu` file using optional dependency `meshio`."""
    import meshio  # noqa: PLC0415  (optional dependency)

    try:
        mesh = meshio.read(str(path))
    except Exception as exc:
        raise ValueError(f"meshio failed to read {path}: {exc}") from exc
    points = np.asarray(mesh.points, dtype=np.float64)
    point_data: dict[str, np.ndarray] = {}
    for name, arr in mesh.point_data.items():
        a = np.asarray(arr)
        if a.ndim == 2 and a.shape[1] == 1:
            a = a[:, 0]
        point_data[name] = a
    cells = [(cb.type, np.asarray(cb.data, dtype=np.int64)) for cb in mesh.cells]
    n_cells = sum(len(data) for _, data in cells)
    return VTUData(points=points, point_data=point_data, cells=cells, n_cells=n_cells)


def read_vtu(path: str | Path, *, prefer_meshio: bool = True) -> VTUData:
    """Read an SU2 `.vtu` volume file, preferring `meshio` if installed."""
    if prefer_meshio:
        try:
            return read_vtu_meshio(path)
        except ImportError:
            pass
    return read_vtu_builtin(path)


def get_scalar_field(vtu: VTUData, name: str) -> np.ndarray:
    """Return a 1D float64 point array by name; sums `Density_0..k` for `'Density'`."""
    if name in vtu.point_data:
        arr = np.asarray(vtu.point_data[name], dtype=np.float64)
        if arr.ndim == 2 and arr.shape[1] == 1:
            arr = arr[:, 0]
        if arr.ndim != 1:
            raise ValueError(f"Field {name!r} is not scalar (shape {arr.shape})")
        return arr
    if name == "Density":
        species = sorted(
            k for k in vtu.point_data if k.startswith("Density_") and k[8:].isdigit()
        )
        if species:
            total = np.zeros(len(vtu.points), dtype=np.float64)
            for key in species:
                total += np.asarray(vtu.point_data[key], dtype=np.float64).ravel()
            return total
    raise KeyError(f"Field {name!r} not found in VTU point_data: {sorted(vtu.point_data)}")


def _extract_2d_edges(cells: list[tuple[str, np.ndarray]]) -> np.ndarray:
    """Return all perimeter edges of 2D triangle and quad cells as an `(E, 2)` int64 array."""
    parts: list[np.ndarray] = []
    for ctype, data in cells:
        if len(data) == 0:
            continue
        if ctype == "triangle":
            parts.append(data[:, [0, 1]])
            parts.append(data[:, [1, 2]])
            parts.append(data[:, [2, 0]])
        elif ctype == "quad":
            parts.append(data[:, [0, 1]])
            parts.append(data[:, [1, 2]])
            parts.append(data[:, [2, 3]])
            parts.append(data[:, [3, 0]])
    if not parts:
        return np.empty((0, 2), dtype=np.int64)
    return np.vstack(parts)


def find_wall_nodes(
    vtu: VTUData,
    radius: float = DEFAULT_RADIUS_M,
    center: tuple[float, float] = DEFAULT_CENTER_M,
    r_tol: float | None = None,
) -> np.ndarray:
    """Identify cylinder wall boundary node indices in `vtu`.

    Uses topological boundary edges (edges belonging to exactly one 2D cell) filtered to
    `|r - radius| <= r_tol` (default `0.05 * radius`). Because boundary edges never include
    off-wall boundary-layer nodes, this remains exact even when Float32 point coordinates
    are close to the micron-scale first-cell height.
    """
    cx, cy = center
    x = vtu.points[:, 0]
    y = vtu.points[:, 1]
    r = np.hypot(x - cx, y - cy)
    tol = 0.05 * radius if r_tol is None else r_tol

    edges = _extract_2d_edges(vtu.cells)
    if len(edges) > 0:
        n_pts = np.int64(len(vtu.points))
        lo = np.minimum(edges[:, 0], edges[:, 1])
        hi = np.maximum(edges[:, 0], edges[:, 1])
        keys = lo * n_pts + hi
        uniq_keys, counts = np.unique(keys, return_counts=True)
        bnd_keys = uniq_keys[counts == 1]
        bnd_nodes = np.unique(np.concatenate([bnd_keys // n_pts, bnd_keys % n_pts]))
        wall_nodes = bnd_nodes[np.abs(r[bnd_nodes] - radius) <= tol]
    else:
        line_nodes = [data.ravel() for ctype, data in vtu.cells if ctype == "line" and len(data)]
        if line_nodes:
            cand = np.unique(np.concatenate(line_nodes))
            wall_nodes = cand[np.abs(r[cand] - radius) <= tol]
        else:
            cand = np.flatnonzero(np.abs(r - radius) <= min(tol, 1e-3 * radius))
            if len(cand) == 0:
                cand = np.flatnonzero(r <= r.min() + 1e-4 * radius)
            if "Heat_Flux" in vtu.point_data:
                hf = np.asarray(vtu.point_data["Heat_Flux"], dtype=np.float64).ravel()
                nz = cand[hf[cand] != 0.0]
                if len(nz) > 0:
                    cand = nz
            wall_nodes = cand

    if len(wall_nodes) == 0:
        raise ValueError(
            f"No wall nodes found within |r - {radius}| <= {tol:.4g} m of center {center}"
        )
    return wall_nodes


def sample_stagnation_line(
    vtu: VTUData,
    field: str = "Temperature_tr",
    radius: float = DEFAULT_RADIUS_M,
    center: tuple[float, float] = DEFAULT_CENTER_M,
) -> tuple[np.ndarray, np.ndarray]:
    """Sample a scalar point field along `y = cy`, `x < cx` (upstream of the body).

    When 2D cells are present, computes exact P1 linear interpolations where mesh edges
    cross `y = cy` (plus vertices lying directly on `y = cy`), sorted ascending in `x`
    from farfield toward the windward wall. Falls back to `LinearNDInterpolator` for
    cell-free point clouds.
    """
    cx, cy = center
    x = vtu.points[:, 0]
    y = vtu.points[:, 1]
    values = get_scalar_field(vtu, field)

    edges = _extract_2d_edges(vtu.cells)
    if len(edges) > 0:
        n_pts = np.int64(len(vtu.points))
        lo = np.minimum(edges[:, 0], edges[:, 1])
        hi = np.maximum(edges[:, 0], edges[:, 1])
        uniq_keys = np.unique(lo * n_pts + hi)
        u = uniq_keys // n_pts
        v = uniq_keys % n_pts

        dy = y - cy
        on_line = (dy == 0.0) & (x < cx)
        x_pts = x[on_line]
        f_pts = values[on_line]

        du = dy[u]
        dv = dy[v]
        straddle = ((du < 0.0) & (dv > 0.0)) | ((du > 0.0) & (dv < 0.0))
        uc = u[straddle]
        vc = v[straddle]
        t = -dy[uc] / (dy[vc] - dy[uc])
        x_c = x[uc] + t * (x[vc] - x[uc])
        f_c = values[uc] + t * (values[vc] - values[uc])
        upstream = x_c < cx

        xs = np.concatenate([x_pts, x_c[upstream]])
        fs = np.concatenate([f_pts, f_c[upstream]])
    else:
        on_line = (np.abs(y - cy) <= 1e-12) & (x < cx)
        if np.count_nonzero(on_line) >= 2:
            xs = x[on_line]
            fs = values[on_line]
        else:
            from scipy.interpolate import LinearNDInterpolator  # noqa: PLC0415

            up = x <= cx - radius + 0.25 * radius
            interp = LinearNDInterpolator(np.column_stack([x[up], y[up]]), values[up])
            x_grid = np.linspace(float(x[up].min()), cx - radius, 500)
            f_grid = interp(x_grid, np.full_like(x_grid, cy))
            ok = np.isfinite(f_grid)
            xs = x_grid[ok]
            fs = f_grid[ok]

    if len(xs) < 2:
        raise ValueError(f"Fewer than 2 stagnation-line samples found for field {field!r}")

    order = np.argsort(xs)
    xs = xs[order]
    fs = fs[order]

    # Merge coincident x locations (within 1e-11 m) so x is strictly increasing.
    keep_x: list[float] = []
    keep_f: list[float] = []
    i = 0
    n = len(xs)
    while i < n:
        j = i + 1
        while j < n and xs[j] - xs[i] <= 1e-11:
            j += 1
        keep_x.append(float(np.mean(xs[i:j])))
        keep_f.append(float(np.mean(fs[i:j])))
        i = j
    return np.asarray(keep_x, dtype=np.float64), np.asarray(keep_f, dtype=np.float64)


def _first_crossing(xs: np.ndarray, fs: np.ndarray, level: float) -> float:
    """First `x` where `fs` reaches `level` from below, linearly interpolated."""
    above = np.flatnonzero(fs >= level)
    if len(above) == 0:
        raise ValueError(f"Profile never reaches level {level:.6g}")
    i = int(above[0])
    if i == 0:
        return float(xs[0])
    df = fs[i] - fs[i - 1]
    if df == 0.0:
        return float(xs[i])
    frac = (level - fs[i - 1]) / df
    return float(xs[i - 1] + frac * (xs[i] - xs[i - 1]))


def find_shock_standoff(
    vtu: VTUData,
    radius: float = DEFAULT_RADIUS_M,
    center: tuple[float, float] = DEFAULT_CENTER_M,
    field: str = "Temperature_tr",
) -> ShockResult:
    """Measure bow-shock standoff distance along the stagnation line `y = cy`.

    Defines the shock location `x_shock` as the first upstream crossing (marching in +x
    from freestream to the shock-layer peak) of the half-rise value
    `0.5 * (f_inf + f_peak)`, linearly interpolated between bracketing edge crossings.
    Standoff is reported as `x_wall - x_shock`, where `x_wall = cx - radius`.

    `Temperature_tr` is the default because it rises sharply at the bow shock to a
    frozen translational-rotational peak and relaxes downward toward the cooler wall,
    keeping the thermal boundary layer out of the rising front. When `field="Density"`,
    the near-wall layer (`x > x_wall - 0.05 * radius`) is excluded from the peak search
    so the cold-wall density spike does not bias the shock position.
    """
    cx, _ = center
    x_wall = cx - radius
    xs, fs = sample_stagnation_line(vtu, field=field, radius=radius, center=center)

    f_inf = float(fs[0])
    if field == "Density":
        outside_bl = xs <= x_wall - 0.05 * radius
        search_len = int(np.count_nonzero(outside_bl))
        if search_len >= 2:
            idx_peak = int(np.argmax(fs[:search_len]))
        else:
            idx_peak = int(np.argmax(fs))
    else:
        idx_peak = int(np.argmax(fs))

    f_peak = float(fs[idx_peak])
    if idx_peak == 0 or f_peak <= f_inf * 1.2:
        raise ValueError(
            f"No bow shock jump detected in {field!r} on stagnation line "
            f"(freestream={f_inf:.4g}, peak={f_peak:.4g})"
        )

    xs_up = xs[: idx_peak + 1]
    fs_up = fs[: idx_peak + 1]
    df = f_peak - f_inf
    x_shock = _first_crossing(xs_up, fs_up, f_inf + 0.5 * df)
    x_10 = _first_crossing(xs_up, fs_up, f_inf + 0.1 * df)
    x_90 = _first_crossing(xs_up, fs_up, f_inf + 0.9 * df)
    standoff = x_wall - x_shock

    return ShockResult(
        standoff_m=float(standoff),
        x_shock_m=float(x_shock),
        x_wall_m=float(x_wall),
        shock_width_m=float(x_90 - x_10),
        field_name=field,
        field_inf=f_inf,
        field_peak=f_peak,
    )


def wall_y_plus(
    vtu: VTUData,
    radius: float = DEFAULT_RADIUS_M,
    center: tuple[float, float] = DEFAULT_CENTER_M,
) -> np.ndarray:
    """y+ of the first off-wall node, for each node of `find_wall_nodes`.

    y+ = rho_w u_tau y1 / mu_w with u_tau = sqrt(tau_w / rho_w) and tau_w = mu_w U1 / y1,
    which reduces to sqrt(rho_w U1 y1 / mu_w). The linear wall gradient holds inside the
    viscous sublayer (y+ < 5), so a value above that means "too coarse", not a measurement.
    It is zero at the stagnation point, where the shear vanishes: gate on the maximum.
    """
    wall = find_wall_nodes(vtu, radius=radius, center=center)
    is_wall = np.zeros(len(vtu.points), dtype=bool)
    is_wall[wall] = True
    e = _extract_2d_edges(vtu.cells)
    e = np.vstack([e, e[:, ::-1]])
    e = e[is_wall[e[:, 0]] & ~is_wall[e[:, 1]]]  # wall node -> off-wall neighbour
    dist = np.linalg.norm(vtu.points[e[:, 1], :2] - vtu.points[e[:, 0], :2], axis=1)
    e, dist = e[np.argsort(-dist)], np.sort(dist)[::-1]
    first = np.full(len(vtu.points), -1)
    first[e[:, 0]] = e[:, 1]  # nearest neighbour is written last
    if (first[wall] < 0).any():
        raise ValueError("wall node without an off-wall neighbour")
    j = first[wall]
    y1 = np.hypot(vtu.points[j, 0] - center[0], vtu.points[j, 1] - center[1]) - radius
    vel = np.asarray(vtu.point_data["Velocity"], dtype=float)
    u1 = np.linalg.norm(vel[j] - vel[wall], axis=1)
    rho = sum(np.asarray(vtu.point_data[f"Density_{k}"], dtype=float)[wall] for k in range(5))
    mu = get_scalar_field(vtu, "Laminar_Viscosity")[wall]
    return np.sqrt(rho * u1 * np.maximum(y1, 0.0) / mu)


def stagnation_wall_heat_flux(
    vtu: VTUData,
    radius: float = DEFAULT_RADIUS_M,
    center: tuple[float, float] = DEFAULT_CENTER_M,
    heat_flux_field: str = "Heat_Flux",
) -> WallStagnationResult:
    """Return `Heat_Flux` [W/m^2] at the wall node nearest `(cx - radius, cy)`."""
    cx, cy = center
    wall_nodes = find_wall_nodes(vtu, radius=radius, center=center)
    x = vtu.points[:, 0]
    y = vtu.points[:, 1]
    d_stag = np.hypot(x[wall_nodes] - (cx - radius), y[wall_nodes] - cy)
    best_i = int(np.argmin(d_stag))
    node = int(wall_nodes[best_i])

    hf = get_scalar_field(vtu, heat_flux_field)
    y_plus: float | None = None
    if "Y_Plus" in vtu.point_data:
        yp_arr = get_scalar_field(vtu, "Y_Plus")
        if np.any(yp_arr[wall_nodes] != 0.0):
            y_plus = float(yp_arr[node])
    try:
        y_plus_max = float(wall_y_plus(vtu, radius=radius, center=center).max())
    except (KeyError, ValueError):
        y_plus_max = None
    hot = int(wall_nodes[int(np.argmax(hf[wall_nodes]))])

    return WallStagnationResult(
        q_w_w_m2=float(hf[node]),
        node_index=node,
        x_m=float(x[node]),
        y_m=float(y[node]),
        dist_to_stag_m=float(d_stag[best_i]),
        y_plus=y_plus,
        y_plus_max=y_plus_max,
        q_peak_w_m2=float(hf[hot]),
        q_peak_deg=float(np.degrees(np.arctan2(y[hot] - cy, -(x[hot] - cx)))),
    )


def read_history_status(run_dir: Path) -> tuple[int | None, float | None]:
    """Read last complete `(Inner_Iter, rms[Rho_0])` from SU2 `history.csv` if present.

    Walks backward from the end of the file so a partially flushed final line from a
    currently running SU2 process is skipped rather than raising an error.
    """
    hist = run_dir / "history.csv"
    if not hist.is_file():
        return None, None
    try:
        text = hist.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None, None
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        return None, None

    header = [col.strip().strip('"').strip() for col in lines[0].split(",")]
    i_iter = header.index("Inner_Iter") if "Inner_Iter" in header else None
    i_res = header.index("rms[Rho_0]") if "rms[Rho_0]" in header else None
    ncols = len(header)

    for ln in reversed(lines[1:]):
        parts = [p.strip() for p in ln.split(",")]
        if len(parts) != ncols:
            continue
        try:
            iteration = int(float(parts[i_iter])) if i_iter is not None else None
            rms_rho0 = float(parts[i_res]) if i_res is not None else None
        except ValueError:
            continue
        return iteration, rms_rho0
    return None, None


def pct_diff(value: float, reference: float) -> float:
    """Signed percentage difference `100 * (value - reference) / reference`."""
    return 100.0 * (value - reference) / reference


def analyze_run(
    path: str | Path,
    *,
    radius: float = DEFAULT_RADIUS_M,
    center: tuple[float, float] = DEFAULT_CENTER_M,
    shock_field: str = "Temperature_tr",
    prefer_meshio: bool = True,
) -> tuple[RunResult, VTUData | None]:
    """Postprocess one run directory (or `.vtu` file) without assuming completion."""
    p = Path(path)
    if p.is_file():
        vtu_path = p
        run_dir = p.parent
        label = p.parent.name or p.name
    else:
        run_dir = p
        vtu_path = p / "vol_solution.vtu"
        label = p.name or p.resolve().name

    iteration, rms_rho0 = read_history_status(run_dir)
    res = RunResult(label=label, path=vtu_path, iteration=iteration, rms_rho0=rms_rho0)

    if not vtu_path.is_file():
        res.error = f"{vtu_path.name} not found"
        return res, None

    try:
        vtu = read_vtu(vtu_path, prefer_meshio=prefer_meshio)
    except (OSError, ValueError, KeyError, NotImplementedError, ET.ParseError) as exc:
        res.error = f"vtu unreadable: {exc}"
        return res, None

    res.n_cells = vtu.n_cells
    notes: list[str] = []

    try:
        res.shock = find_shock_standoff(vtu, radius=radius, center=center, field=shock_field)
    except (ValueError, KeyError) as exc:
        notes.append(f"shock: {exc}")

    try:
        res.wall = stagnation_wall_heat_flux(vtu, radius=radius, center=center)
    except (ValueError, KeyError) as exc:
        notes.append(f"wall: {exc}")

    if notes:
        res.error = "; ".join(notes)
    return res, vtu


def format_comparison_table(
    results: list[RunResult],
    *,
    standoff_band_m: tuple[float, float] = TARGET_STANDOFF_BAND_M,
    target_qw_w_m2: float = TARGET_QW_W_M2,
    notes: tuple[str, ...] = HULL_NOTES,
) -> str:
    """Format a plain-text comparison table against the reference values (hull: target 3)."""
    lo_m, hi_m = standoff_band_m
    target_qw_mw = target_qw_w_m2 / 1e6
    show_notes = any(r.error for r in results)
    dec = 3 if lo_m >= 0.1 else 5  # a 10 mm standoff needs more than millimetres

    headers = [
        "Run",
        "Cells",
        "Iter",
        "rms[Rho_0]",
        "Standoff [m]",
        f"vs {lo_m:.{dec - 1}f} / {hi_m:.{dec - 1}f} m",
        "q_w [MW/m^2]",
        f"vs {target_qw_mw:.3f}",
        "peak q_w @ angle",
        "max y+",
    ]
    if show_notes:
        headers.append("Note")

    rows: list[list[str]] = []
    for r in results:
        cells_s = f"{r.n_cells}" if r.n_cells is not None else "-"
        iter_s = f"{r.iteration}" if r.iteration is not None else "-"
        rms_s = f"{r.rms_rho0:.2f}" if r.rms_rho0 is not None else "-"
        if r.shock is not None:
            s_m = r.shock.standoff_m
            standoff_s = f"{s_m:.{dec}f}"
            standoff_pct_s = f"{pct_diff(s_m, lo_m):+6.1f}% / {pct_diff(s_m, hi_m):+6.1f}%"
        else:
            standoff_s = "-"
            standoff_pct_s = "-"
        if r.wall is not None:
            qw_mw = r.wall.q_w_w_m2 / 1e6
            qw_s = f"{qw_mw:.4f}"
            qw_pct_s = f"{pct_diff(r.wall.q_w_w_m2, target_qw_w_m2):+6.1f}%"
            yp_s = f"{r.wall.y_plus_max:.3f}" if r.wall.y_plus_max is not None else "unknown"
            if r.wall.q_peak_w_m2 is not None and r.wall.q_peak_deg is not None:
                peak_s = f"{r.wall.q_peak_w_m2 / 1e6:.4f} @ {abs(r.wall.q_peak_deg):.0f} deg"
            else:
                peak_s = "-"
        else:
            qw_s = "-"
            qw_pct_s = "-"
            yp_s = "-"
            peak_s = "-"
        row = [r.label, cells_s, iter_s, rms_s, standoff_s, standoff_pct_s, qw_s, qw_pct_s,
               peak_s, yp_s]
        if show_notes:
            row.append(r.error or "")
        rows.append(row)

    widths = [max([len(headers[c]), *(len(row[c]) for row in rows)]) for c in range(len(headers))]
    left_cols = {0, len(headers) - 1} if show_notes else {0}

    def _fmt_row(cols: list[str]) -> str:
        parts = [
            cols[i].ljust(widths[i]) if i in left_cols else cols[i].rjust(widths[i])
            for i in range(len(cols))
        ]
        return "  ".join(parts).rstrip()

    lines = [
        *notes,
        "",
        _fmt_row(headers),
        _fmt_row(["-" * w for w in widths]),
    ]
    lines.extend(_fmt_row(row) for row in rows)
    return "\n".join(lines)


def plot_runs(
    items: list[tuple[RunResult, VTUData | None]],
    out_path: str | Path,
    *,
    radius: float = DEFAULT_RADIUS_M,
    center: tuple[float, float] = DEFAULT_CENTER_M,
    shock_field: str = "Temperature_tr",
    standoff_band_m: tuple[float, float] = TARGET_STANDOFF_BAND_M,
    target_qw_w_m2: float = TARGET_QW_W_M2,
) -> Path:
    """Plot stagnation-line shock profiles and windward wall `q_w(theta)` across runs."""
    import matplotlib  # noqa: PLC0415

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: PLC0415

    cx, cy = center
    x_wall = cx - radius
    fig, (ax_s, ax_q) = plt.subplots(1, 2, figsize=(12, 4.5), dpi=140)

    for res, vtu in items:
        if vtu is None:
            continue
        tag = f"{res.label} ({res.n_cells} cells)" if res.n_cells is not None else res.label
        try:
            xs, fs = sample_stagnation_line(vtu, field=shock_field, radius=radius, center=center)
            ax_s.plot(x_wall - xs, fs, label=tag)
        except (ValueError, KeyError):
            pass
        try:
            wall_nodes = find_wall_nodes(vtu, radius=radius, center=center)
            hf = get_scalar_field(vtu, "Heat_Flux")[wall_nodes] / 1e6
            # Angle from windward stagnation point (-R, 0), in degrees [-90, 90].
            theta = np.degrees(
                np.arctan2(vtu.points[wall_nodes, 1] - cy, -(vtu.points[wall_nodes, 0] - cx))
            )
            wind = np.abs(theta) <= 95.0
            order = np.argsort(theta[wind])
            ax_q.plot(theta[wind][order], hf[wind][order], label=tag)
        except (ValueError, KeyError):
            pass

    ax_s.axvspan(
        standoff_band_m[0],
        standoff_band_m[1],
        color="0.88",
        label=f"Reference standoff ({standoff_band_m[0]:.3g}-{standoff_band_m[1]:.3g} m)",
    )
    ax_s.set(
        xlabel="Distance upstream of wall, x_wall - x [m]",
        ylabel=f"{shock_field}",
        title="Stagnation line (y = 0)",
        xlim=(0.0, radius / 1.5),
    )
    ax_s.grid(alpha=0.3)
    ax_s.legend(fontsize=8)

    ax_q.axhline(
        target_qw_w_m2 / 1e6,
        color="k",
        ls="--",
        lw=1.0,
        label=f"Reference q_w ({target_qw_w_m2 / 1e6:.3f} MW/m^2)",
    )
    ax_q.set(
        xlabel="Angle from stagnation point [deg]",
        ylabel="Wall heat flux q_w [MW/m^2]",
        title="Windward wall heat flux",
        xlim=(-90.0, 90.0),
    )
    ax_q.grid(alpha=0.3)
    ax_q.legend(fontsize=8)

    fig.tight_layout()
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Postprocess SU2 NEMO vol_solution.vtu files for validation target 3."
    )
    ap.add_argument(
        "runs",
        nargs="*",
        default=["cfd/su2"],
        help="SU2 run directories or vol_solution.vtu paths (default: cfd/su2)",
    )
    ap.add_argument("--radius", type=float, default=DEFAULT_RADIUS_M, help="cylinder radius [m]")
    ap.add_argument(
        "--case", choices=("hull", "heg"), default="hull",
        help="reference values; heg is the shock-tunnel cylinder and sets --radius itself",
    )
    ap.add_argument(
        "--shock-field",
        default="Temperature_tr",
        help="point field used to locate the bow shock (default: Temperature_tr; also Density)",
    )
    ap.add_argument(
        "--no-meshio",
        action="store_true",
        help="force the built-in VTK XML binary-appended reader even if meshio is installed",
    )
    ap.add_argument(
        "--plot",
        default=None,
        help="optional output image path for stagnation-line and windward wall q_w plots",
    )
    args = ap.parse_args(argv)
    ref: dict = {}
    notes = HULL_NOTES
    if args.case == "heg":
        ref = heg_targets()
        args.radius, notes = ref.pop("radius"), ref.pop("notes")

    items = [
        analyze_run(
            run,
            radius=args.radius,
            shock_field=args.shock_field,
            prefer_meshio=not args.no_meshio,
        )
        for run in args.runs
    ]
    results = [res for res, _ in items]
    print(format_comparison_table(results, notes=notes, **ref))

    if args.plot:
        out = plot_runs(items, args.plot, radius=args.radius, shock_field=args.shock_field, **ref)
        print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
