#!/usr/bin/env python3
"""
two_part_mold.py

Generate a two-plate injection mold from an STL part.

Outputs two STL files (upper and lower mold halves) containing:
    * Cavity matching the input part
    * Sprue (entry channel through the upper plate)
    * Runner (along the parting plane, sprue -> gate)
    * Gate (small-radius connection from runner into the cavity)
    * Vents at the parting plane, opposite the gate, to release trapped air
    * Dowel pins on the lower half / clearance sockets in the upper half

Read these limitations before sending output to a shop:
    1. Flat parting plane only. Parts with significant features on both
       sides of every axis-aligned midplane need a contoured parting
       surface, which this script does not generate.
    2. No undercut detection. If the part has undercuts relative to the
       parting axis, the halves will not separate. Add draft, redesign
       the part, or model side-actions / lifters in CAD.
    3. No cooling channels. Add those in CAD before manufacturing.
    4. Sprue is modeled as a straight cylinder; production sprues are
       tapered (1-2 deg of draft per side) for ejection. Add the taper
       in CAD if you are going to mold this seriously.
    5. Ejector pin holes are placed on a uniform grid when requested.
       Review them against your part geometry before committing.
    6. The gate is sized small (default 0.8 mm radius) to minimize the
       witness mark on the part. For viscous polymers or larger parts,
       you will want to enlarge it or switch to a fan / tab gate.

Dependencies:
    pip install numpy trimesh manifold3d shapely
    pip install matplotlib   # optional, only needed for --preview PNGs

Silhouette-aware vent placement uses mesh sectioning + shapely (no
rtree required), so it works on any platform shapely supports.

Example:
    python two_part_mold.py widget.stl --out-dir ./mold \\
        --parting-axis z --gate-axis x \\
        --padding 12 --sprue-radius 3.5 --runner-radius 2.5 \\
        --ejector-grid 3
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import trimesh


# ---------- helpers ----------

def axis_index(axis):
    return {"x": 0, "y": 1, "z": 2}[axis.lower()]


def axis_unit(idx):
    v = np.zeros(3)
    v[idx] = 1.0
    return v


def cyl_between(p1, p2, radius, sections=48):
    """Cylinder spanning two 3D points."""
    return trimesh.creation.cylinder(
        radius=radius,
        segment=np.array([p1, p2], dtype=float),
        sections=sections,
    )


def load_and_repair(path):
    """Load STL, combine sub-meshes, repair if needed."""
    mesh = trimesh.load_mesh(str(path), force="mesh")
    if not isinstance(mesh, trimesh.Trimesh):
        mesh = trimesh.util.concatenate(list(mesh.geometry.values()))

    if not mesh.is_watertight:
        print("[warn] Input mesh is not watertight; attempting repair.")
        mesh.merge_vertices()
        mesh.update_faces(mesh.unique_faces())
        mesh.remove_degenerate_faces()
        mesh.fill_holes()
        mesh.fix_normals()
        if not mesh.is_watertight:
            print("[warn] Repair did not fully close the mesh. "
                  "Boolean operations may fail or leave artifacts.")
    return mesh


# ---------- mold features ----------

def make_mold_block(part, padding):
    bounds = part.bounds.copy()
    center = (bounds[0] + bounds[1]) / 2.0
    extents = (bounds[1] - bounds[0]) + 2.0 * padding
    blk = trimesh.creation.box(extents=extents)
    blk.apply_translation(center)
    return blk


def make_feed_system(part_bounds, parting_axis_idx, parting_offset,
                     mold_bounds, gate_axis_idx,
                     sprue_radius, runner_radius, gate_radius,
                     gate_penetration_frac=0.5):
    """
    Build sprue + runner + gate as a single union mesh.

    Sprue: along the parting axis, from outer mold face to parting plane,
           positioned just outside the part on the gate-axis low side.
    Runner: along the gate axis on the parting plane, from sprue base
            inward to the part bbox edge.
    Gate: a small-radius stub continuing into the part. It penetrates
          by gate_penetration_frac of the part bbox extent along the
          gate axis to guarantee an overlap with curved surfaces.
    """
    other_axes = [i for i in range(3) if i not in (parting_axis_idx, gate_axis_idx)]
    other_idx = other_axes[0]

    gate_side_low = part_bounds[0][gate_axis_idx]
    gate_side_high = part_bounds[1][gate_axis_idx]
    gate_extent = gate_side_high - gate_side_low
    mold_low_gate = mold_bounds[0][gate_axis_idx]

    # Sprue position: halfway between mold edge and part edge on the
    # negative-gate-axis side. Centered on the perpendicular axis.
    sprue_along_gate = (mold_low_gate + gate_side_low) / 2.0
    sprue_along_other = (part_bounds[0][other_idx] + part_bounds[1][other_idx]) / 2.0

    sprue_top = np.zeros(3)
    sprue_bottom = np.zeros(3)
    sprue_top[gate_axis_idx] = sprue_along_gate
    sprue_bottom[gate_axis_idx] = sprue_along_gate
    sprue_top[other_idx] = sprue_along_other
    sprue_bottom[other_idx] = sprue_along_other
    # Poke through the top face by a small amount so the sprue opens
    # cleanly to the outside after the boolean subtraction.
    sprue_top[parting_axis_idx] = mold_bounds[1][parting_axis_idx] + 0.5
    sprue_bottom[parting_axis_idx] = parting_offset

    sprue = cyl_between(sprue_top, sprue_bottom, sprue_radius)

    # Runner: parting plane, from sprue base inward to part bbox edge
    runner_start = sprue_bottom.copy()
    runner_end = sprue_bottom.copy()
    runner_end[gate_axis_idx] = gate_side_low
    runner = cyl_between(runner_start, runner_end, runner_radius)

    # Gate: small radius, penetrates into part bbox to guarantee overlap
    gate_start = runner_end.copy()
    gate_end = runner_end.copy()
    gate_end[gate_axis_idx] = gate_side_low + gate_extent * gate_penetration_frac
    gate = cyl_between(gate_start, gate_end, gate_radius)

    return trimesh.boolean.union([sprue, runner, gate])


def _silhouette_polygons(part_mesh, parting_axis_idx, parting_offset):
    """
    Slice the part at the parting plane and return (outer_polygon, transform):
    a single shapely Polygon representing the outer silhouette in 2D plane
    coordinates, plus the 4x4 matrix that maps planar coords back to world.

    Uses mesh sectioning + shapely.ops.polygonize, which does NOT depend
    on rtree. (trimesh's own .polygons_full triggers rtree internally
    via its enclosure-tree code.)
    """
    from shapely.geometry import LineString
    from shapely.ops import polygonize, unary_union

    plane_origin = np.zeros(3)
    plane_origin[parting_axis_idx] = parting_offset
    plane_normal = axis_unit(parting_axis_idx)

    section = part_mesh.section(plane_origin=plane_origin,
                                plane_normal=plane_normal)
    if section is None:
        return None, None

    if hasattr(section, "to_2D"):
        planar, transform = section.to_2D()
    else:
        planar, transform = section.to_planar()

    loops = []
    for ent in planar.entities:
        if not getattr(ent, "closed", False):
            continue
        pts = planar.vertices[ent.points]
        if len(pts) >= 3:
            loops.append(LineString(pts))

    if not loops:
        return None, None

    polygons = list(polygonize(unary_union(loops)))
    if not polygons:
        return None, None

    # The outer silhouette is the largest polygon. Internal loops (holes
    # in the part — bores, spoke gaps, etc.) come back as smaller polygons
    # which we ignore for vent placement, since the cavity-to-vent
    # connection happens at the part's outer boundary.
    outer = max(polygons, key=lambda p: p.area)
    return outer, transform


def _silhouette_at_y(outer_polygon, transform, gate_axis_idx,
                     parting_axis_idx, world_y, parting_offset):
    """
    Find the largest gate-axis world coordinate where the silhouette
    extends, on the line where the perpendicular axis equals world_y.
    Returns None if the line misses the silhouette.
    """
    if outer_polygon is None:
        return None

    from shapely.geometry import LineString

    other_idx = ({0, 1, 2} - {gate_axis_idx, parting_axis_idx}).pop()
    inv = np.linalg.inv(transform)

    p0_world = np.zeros(3)
    p0_world[other_idx] = world_y
    p0_world[parting_axis_idx] = parting_offset
    p1_world = p0_world.copy()
    p1_world[gate_axis_idx] = 100.0

    p0_planar = (inv @ np.append(p0_world, 1.0))[:2]
    p1_planar = (inv @ np.append(p1_world, 1.0))[:2]

    direction = p1_planar - p0_planar
    norm = np.linalg.norm(direction)
    if norm < 1e-9:
        return None
    direction /= norm

    extent = 1.0e4
    line = LineString([p0_planar - direction * extent,
                       p0_planar + direction * extent])

    inter = outer_polygon.intersection(line)
    if inter.is_empty:
        return None

    coords = []
    if hasattr(inter, "geoms"):
        for g in inter.geoms:
            if hasattr(g, "coords"):
                coords.extend(list(g.coords))
    elif hasattr(inter, "coords"):
        coords.extend(list(inter.coords))

    if not coords:
        return None

    max_world_gate = None
    for c in coords:
        w = transform @ np.array([c[0], c[1], 0.0, 1.0])
        v = float(w[gate_axis_idx])
        if max_world_gate is None or v > max_world_gate:
            max_world_gate = v
    return max_world_gate


def _choose_vent_positions(part_mesh, part_bounds, parting_axis_idx,
                           parting_offset, gate_axis_idx, n_vents,
                           vent_width):
    """
    Sample silhouette across the part and pick the n_vents Y positions
    where the silhouette is deepest. Returns a list of (y, silhouette_x)
    tuples sorted by Y, or None if the slice is empty or could not find
    enough sufficiently-separated valleys.
    """
    other_idx = ({0, 1, 2} - {gate_axis_idx, parting_axis_idx}).pop()

    y_min = part_bounds[0][other_idx] + vent_width
    y_max = part_bounds[1][other_idx] - vent_width
    if y_min >= y_max:
        return None

    outer_polygon, transform = _silhouette_polygons(
        part_mesh, parting_axis_idx, parting_offset)
    if outer_polygon is None:
        return None

    n_samples = max(60, n_vents * 12)
    y_samples = np.linspace(y_min, y_max, n_samples)

    hits = []
    for y in y_samples:
        x = _silhouette_at_y(outer_polygon, transform, gate_axis_idx,
                             parting_axis_idx, y, parting_offset)
        if x is not None:
            hits.append((float(y), x))

    if not hits:
        return None

    hits.sort(key=lambda t: t[1])
    min_sep = max(vent_width * 1.5, (y_max - y_min) / (n_vents + 1))
    chosen = []
    for y, x in hits:
        if all(abs(y - cy) >= min_sep for cy, _ in chosen):
            chosen.append((y, x))
            if len(chosen) >= n_vents:
                break

    if len(chosen) < n_vents:
        return None

    chosen.sort(key=lambda t: t[0])
    return chosen


def make_vents(part_bounds, parting_axis_idx, parting_offset, mold_bounds,
               gate_axis_idx, vent_thickness, vent_width,
               cavity_overlap_mm=2.0, n_vents=2, side="upper",
               part_mesh=None):
    """
    Build vent slots on the parting plane on the side opposite the gate.

    Each vent's INNER edge is anchored to the actual silhouette (offset
    inward by `cavity_overlap_mm`), so the slot is guaranteed to connect
    to the cavity. Y positions are chosen at the deepest silhouette
    valleys to maximize and equalize visible vent length.

    The slot sits ENTIRELY on one half of the mold (the cavity / upper
    half by convention). Falls back to evenly-spaced placement using the
    bbox edge as a silhouette estimate if mesh sectioning fails.
    """
    other_idx = ({0, 1, 2} - {gate_axis_idx, parting_axis_idx}).pop()

    far_part = part_bounds[1][gate_axis_idx]
    far_mold = mold_bounds[1][gate_axis_idx]

    positions = None
    if part_mesh is not None and n_vents > 0:
        try:
            positions = _choose_vent_positions(
                part_mesh, part_bounds, parting_axis_idx, parting_offset,
                gate_axis_idx, n_vents, vent_width)
        except Exception as exc:
            print(f"[warn] silhouette analysis raised {exc!r}; "
                  "falling back to bbox-based vent placement.")
            positions = None
        if positions is None:
            print("[warn] vent silhouette analysis returned nothing; "
                  "falling back to bbox-based vent placement.")

    if positions is None:
        positions = []
        for k in range(n_vents):
            frac = (k + 1) / (n_vents + 1)
            y = (part_bounds[0][other_idx]
                 + frac * (part_bounds[1][other_idx] - part_bounds[0][other_idx]))
            positions.append((y, far_part))

    # Extend the vent box across the parting plane by a tiny epsilon
    # in the direction OPPOSITE the chosen side. This ensures:
    #   1. The vent box's bottom face is not coplanar with the parting cut
    #      (which would leave non-manifold edges in the upper half)
    #   2. After the parting cut, the vent slot opens cleanly through the
    #      parting face on the chosen side, instead of being a closed
    #      pocket sealed by a sub-layer-thick sliver of mold material
    # The opposite half ends up with an epsilon-deep dimple at each vent
    # location; at 1 micron this is invisible and well below 3D-printer
    # or CNC resolution, and the parting-face seal is still effectively flat.
    epsilon = 1e-3
    if side == "upper":
        vent_min = parting_offset - epsilon
        vent_max = parting_offset + vent_thickness
    else:
        vent_min = parting_offset - vent_thickness
        vent_max = parting_offset + epsilon
    vent_center_along_parting = (vent_min + vent_max) / 2.0
    vent_extent_along_parting = vent_max - vent_min

    outer_x = far_mold + 0.5
    vents = []
    for y_pos, silhouette_x in positions:
        inner_x = silhouette_x - cavity_overlap_mm

        center = np.zeros(3)
        center[gate_axis_idx] = (inner_x + outer_x) / 2.0
        center[other_idx] = y_pos
        center[parting_axis_idx] = vent_center_along_parting

        extents = np.zeros(3)
        extents[gate_axis_idx] = outer_x - inner_x
        extents[other_idx] = vent_width
        extents[parting_axis_idx] = vent_extent_along_parting

        v = trimesh.creation.box(extents=extents)
        v.apply_translation(center)
        vents.append(v)

    return trimesh.boolean.union(vents)


def make_alignment_pins(mold_bounds, part_bounds, parting_axis_idx,
                        parting_offset, pin_radius, pin_height, hole_clearance):
    """
    Build dowel pins (positive geometry for the lower half) and the
    matching clearance holes (negative geometry for the upper half),
    one at each corner of the parting-plane footprint.

    Pins are placed in the padding region between the part bounding box
    and the mold edge. Putting them inside the part bbox area can collide
    with vents, gates, or other features that live near the silhouette,
    which would let plastic leak past the alignment pin during a shot.
    """
    other_axes = [i for i in range(3) if i != parting_axis_idx]

    pins = []
    holes = []
    for sx in (-1, 1):
        for sy in (-1, 1):
            # Midpoint between mold edge and part bbox edge on each
            # perpendicular axis. Always falls inside the padding zone.
            if sx < 0:
                c0 = (mold_bounds[0][other_axes[0]]
                      + part_bounds[0][other_axes[0]]) / 2.0
            else:
                c0 = (mold_bounds[1][other_axes[0]]
                      + part_bounds[1][other_axes[0]]) / 2.0
            if sy < 0:
                c1 = (mold_bounds[0][other_axes[1]]
                      + part_bounds[0][other_axes[1]]) / 2.0
            else:
                c1 = (mold_bounds[1][other_axes[1]]
                      + part_bounds[1][other_axes[1]]) / 2.0

            p_low = np.zeros(3)
            p_high = np.zeros(3)
            p_low[other_axes[0]] = c0
            p_high[other_axes[0]] = c0
            p_low[other_axes[1]] = c1
            p_high[other_axes[1]] = c1
            p_low[parting_axis_idx] = parting_offset - 0.5
            p_high[parting_axis_idx] = parting_offset + pin_height

            pins.append(cyl_between(p_low, p_high, pin_radius))
            holes.append(cyl_between(p_low, p_high, pin_radius + hole_clearance))

    return trimesh.boolean.union(pins), trimesh.boolean.union(holes)


def split_mold(mold_mesh, parting_axis_idx, parting_offset):
    """
    Cut the mold along the parting plane via boolean intersection
    against half-space boxes. Avoids the networkx dependency that
    trimesh.intersections.slice_mesh_plane needs for capping.
    """
    bounds = mold_mesh.bounds
    extents = bounds[1] - bounds[0]
    big = float(np.max(extents)) * 4.0

    cutter_extents = (extents * 3.0).astype(float)
    cutter_extents[parting_axis_idx] = big

    upper_cutter = trimesh.creation.box(extents=cutter_extents)
    upper_center = (bounds[0] + bounds[1]) / 2.0
    upper_center[parting_axis_idx] = parting_offset + big / 2.0
    upper_cutter.apply_translation(upper_center)

    lower_cutter = trimesh.creation.box(extents=cutter_extents)
    lower_center = (bounds[0] + bounds[1]) / 2.0
    lower_center[parting_axis_idx] = parting_offset - big / 2.0
    lower_cutter.apply_translation(lower_center)

    upper = trimesh.boolean.intersection([mold_mesh, upper_cutter])
    lower = trimesh.boolean.intersection([mold_mesh, lower_cutter])
    return upper, lower


def add_ejector_holes(half_mesh, part_bounds, parting_axis_idx, parting_offset,
                      mold_bounds, ejector_radius, grid):
    """
    Drill an N x N grid of ejector pin holes through the lower half,
    from the outer face up past the parting plane.
    """
    if grid <= 0:
        return half_mesh

    other_axes = [i for i in range(3) if i != parting_axis_idx]
    pins = []
    for i in range(grid):
        for j in range(grid):
            cx = part_bounds[0][other_axes[0]] + (i + 0.5) / grid * (
                part_bounds[1][other_axes[0]] - part_bounds[0][other_axes[0]])
            cy = part_bounds[0][other_axes[1]] + (j + 0.5) / grid * (
                part_bounds[1][other_axes[1]] - part_bounds[0][other_axes[1]])

            p_low = np.zeros(3)
            p_high = np.zeros(3)
            p_low[other_axes[0]] = cx
            p_high[other_axes[0]] = cx
            p_low[other_axes[1]] = cy
            p_high[other_axes[1]] = cy
            p_low[parting_axis_idx] = mold_bounds[0][parting_axis_idx] - 0.5
            p_high[parting_axis_idx] = parting_offset + 0.5

            pins.append(cyl_between(p_low, p_high, ejector_radius))

    pin_union = trimesh.boolean.union(pins)
    return trimesh.boolean.difference([half_mesh, pin_union])


# ---------- preview rendering ----------

def write_preview_images(part, upper, lower, parting_axis_idx, parting_offset,
                         out_dir, stem):
    """
    Save two PNGs to out_dir:
      <stem>_overview.png        - isometric view of upper/lower/part
      <stem>_parting_section.png - 2D cross-section through the parting plane

    Matplotlib is imported lazily so the script still produces STLs even
    if matplotlib is not installed.
    """
    try:
        import matplotlib
        matplotlib.use("Agg")  # no display required
        import matplotlib.pyplot as plt
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    except ImportError:
        print("[warn] matplotlib not available; skipping preview PNGs. "
              "Install with: pip install matplotlib")
        return

    def _plot_mesh(ax, mesh, color, alpha=0.6, edge_alpha=0.15):
        tris = mesh.vertices[mesh.faces]
        coll = Poly3DCollection(
            tris, alpha=alpha, facecolor=color,
            edgecolor=(0, 0, 0, edge_alpha), linewidth=0.2)
        ax.add_collection3d(coll)

    def _setup_axes(ax, bounds, title):
        c = (bounds[0] + bounds[1]) / 2.0
        r = float(np.max(bounds[1] - bounds[0])) / 2.0
        ax.set_xlim(c[0] - r, c[0] + r)
        ax.set_ylim(c[1] - r, c[1] + r)
        ax.set_zlim(c[2] - r, c[2] + r)
        ax.set_box_aspect([1, 1, 1])
        ax.set_title(title, fontsize=11)
        ax.view_init(elev=22, azim=-58)
        ax.set_xlabel("X"); ax.set_ylabel("Y"); ax.set_zlabel("Z")

    all_bounds = np.array([
        np.minimum(upper.bounds[0], lower.bounds[0]),
        np.maximum(upper.bounds[1], lower.bounds[1]),
    ])

    # ---- isometric overview ----
    fig = plt.figure(figsize=(15, 5))
    ax1 = fig.add_subplot(131, projection="3d")
    _plot_mesh(ax1, upper, "#5a9bd4")
    _setup_axes(ax1, all_bounds, "Upper half (cavity / A-side)\nsprue enters from top")

    ax2 = fig.add_subplot(132, projection="3d")
    _plot_mesh(ax2, lower, "#d97757")
    _setup_axes(ax2, all_bounds, "Lower half (core / B-side)\ndowel pins sticking up")

    ax3 = fig.add_subplot(133, projection="3d")
    _plot_mesh(ax3, part, "#888888", alpha=0.85, edge_alpha=0.3)
    _setup_axes(ax3, all_bounds, "Original part\n(for scale reference)")

    plt.tight_layout()
    overview_path = out_dir / f"{stem}_overview.png"
    plt.savefig(str(overview_path), dpi=140, bbox_inches="tight")
    plt.close(fig)

    # ---- parting-plane cross-section ----
    plane_normal = axis_unit(parting_axis_idx)
    other_axes = [i for i in range(3) if i != parting_axis_idx]

    fig, ax = plt.subplots(1, 2, figsize=(14, 6))
    epsilon = 1e-3
    panels = [
        (ax[0], lower, "Lower half — slice just below parting plane",
         "#d97757", parting_offset - epsilon),
        (ax[1], upper, "Upper half — slice just above parting plane",
         "#5a9bd4", parting_offset + epsilon),
    ]

    plane_origin = np.zeros(3)

    for axi, mesh, title, color, z in panels:
        plane_origin[parting_axis_idx] = z
        section = mesh.section(plane_origin=plane_origin,
                               plane_normal=plane_normal)
        if section is not None:
            try:
                planar, _ = section.to_2D()
                for entity in planar.entities:
                    pts = planar.vertices[entity.points]
                    axi.fill(pts[:, 0], pts[:, 1], color=color,
                             alpha=0.5, edgecolor="black", linewidth=0.8)
            except Exception as exc:
                print(f"[warn] could not render section for {title}: {exc}")
        axi.set_aspect("equal")
        axi.set_title(title, fontsize=11)
        axi.set_xlabel(f"axis {other_axes[0]} (mm)")
        axi.set_ylabel(f"axis {other_axes[1]} (mm)")
        axi.grid(True, alpha=0.3)

    plt.tight_layout()
    section_path = out_dir / f"{stem}_parting_section.png"
    plt.savefig(str(section_path), dpi=140, bbox_inches="tight")
    plt.close(fig)

    print(f"[done] Wrote {overview_path}")
    print(f"[done] Wrote {section_path}")


# ---------- driver ----------

def parse_args():
    p = argparse.ArgumentParser(
        description="Generate a two-part injection mold from an STL part.")
    p.add_argument("input", type=Path, help="Input STL file")
    p.add_argument("--out-dir", type=Path, default=Path("."),
                   help="Output directory (default: current).")

    p.add_argument("--padding", type=float, default=10.0,
                   help="Wall thickness around part on each side, mm (default 10).")
    p.add_argument("--parting-axis", default="z", choices=["x", "y", "z"],
                   help="Axis perpendicular to the parting plane (default z).")
    p.add_argument("--parting-offset", type=float, default=None,
                   help="Coord along parting axis (default: part bbox midpoint).")
    p.add_argument("--gate-axis", default="x", choices=["x", "y", "z"],
                   help="Axis along which the runner enters the part (default x).")

    p.add_argument("--sprue-radius", type=float, default=3.0)
    p.add_argument("--runner-radius", type=float, default=2.5)
    p.add_argument("--gate-radius", type=float, default=0.8,
                   help="Gate radius, mm. Keep small to minimize witness mark.")
    p.add_argument("--gate-penetration", type=float, default=0.5,
                   help="Fraction of part bbox the gate cylinder penetrates "
                        "to guarantee overlap on curved surfaces (default 0.5).")

    p.add_argument("--vent-thickness", type=float, default=0.2,
                   help="Vent slot thickness, mm. Production steel molds use "
                        "0.025-0.05 (wire EDM); 0.2 is realistic for a "
                        "3D-printed or CNC-machined soft mold.")
    p.add_argument("--vent-width", type=float, default=4.0)
    p.add_argument("--vent-count", type=int, default=2)
    p.add_argument("--vent-side", default="upper", choices=["upper", "lower"],
                   help="Which mold half holds the vent slots (default upper, "
                        "the cavity side, matching production convention).")

    p.add_argument("--pin-radius", type=float, default=3.0)
    p.add_argument("--pin-height", type=float, default=8.0)
    p.add_argument("--hole-clearance", type=float, default=0.15,
                   help="Diametral clearance for dowel sockets, mm.")

    p.add_argument("--ejector-grid", type=int, default=0,
                   help="If > 0, drills an N x N grid of ejector pin holes "
                        "through the lower half.")
    p.add_argument("--ejector-radius", type=float, default=1.5)

    p.add_argument("--no-preview", action="store_true",
                   help="Skip writing preview PNGs.")
    return p.parse_args()


def main():
    args = parse_args()

    if args.parting_axis == args.gate_axis:
        sys.exit("--parting-axis and --gate-axis must be different.")

    parting_idx = axis_index(args.parting_axis)
    gate_idx = axis_index(args.gate_axis)

    print(f"[info] Loading {args.input}")
    part = load_and_repair(args.input)
    part_bounds = part.bounds

    if args.parting_offset is None:
        parting_offset = (part_bounds[0][parting_idx] + part_bounds[1][parting_idx]) / 2.0
    else:
        parting_offset = args.parting_offset
    print(f"[info] Parting plane: {args.parting_axis} = {parting_offset:.3f}")

    print("[info] Building mold block.")
    block = make_mold_block(part, args.padding)
    mold_bounds = block.bounds

    print("[info] Building sprue / runner / gate.")
    feed = make_feed_system(
        part_bounds, parting_idx, parting_offset, mold_bounds, gate_idx,
        args.sprue_radius, args.runner_radius, args.gate_radius,
        gate_penetration_frac=args.gate_penetration)

    print("[info] Building vents.")
    vents = make_vents(
        part_bounds, parting_idx, parting_offset, mold_bounds, gate_idx,
        args.vent_thickness, args.vent_width, n_vents=args.vent_count,
        side=args.vent_side, part_mesh=part)

    print("[info] Carving cavity (slow step on complex parts).")
    cavity_negative = trimesh.boolean.union([part, feed, vents])
    mold_solid = trimesh.boolean.difference([block, cavity_negative])

    print("[info] Splitting mold along parting plane.")
    upper, lower = split_mold(mold_solid, parting_idx, parting_offset)

    print("[info] Adding alignment pins / sockets.")
    pins_solid, pin_holes = make_alignment_pins(
        mold_bounds, part_bounds, parting_idx, parting_offset,
        args.pin_radius, args.pin_height, args.hole_clearance)
    lower = trimesh.boolean.union([lower, pins_solid])
    upper = trimesh.boolean.difference([upper, pin_holes])

    if args.ejector_grid > 0:
        print(f"[info] Drilling {args.ejector_grid} x {args.ejector_grid} ejector pin holes.")
        lower = add_ejector_holes(
            lower, part_bounds, parting_idx, parting_offset, mold_bounds,
            args.ejector_radius, args.ejector_grid)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    upper_path = args.out_dir / f"{args.input.stem}_mold_upper.stl"
    lower_path = args.out_dir / f"{args.input.stem}_mold_lower.stl"
    upper.export(str(upper_path))
    lower.export(str(lower_path))
    print(f"[done] Wrote {upper_path}")
    print(f"[done] Wrote {lower_path}")

    if not args.no_preview:
        write_preview_images(part, upper, lower, parting_idx, parting_offset,
                             args.out_dir, args.input.stem)

    print()
    print("Written with Love by Green Shoe Garage")


if __name__ == "__main__":
    main()
