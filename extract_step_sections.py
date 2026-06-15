"""Extract transverse screening envelopes from a closed STEP hull solid.

The generated JSON is accepted by bulkhead_optimizer.py. OpenCascade is used
only for STEP import and robust plane/solid intersection. The current screening
solver consumes breadth/depth envelopes; preserving full section polygons is a
future accuracy upgrade.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

# Use OCC.Core imports for pythonocc-core 7.9.0
import OCC.Core.BRep as BRep
import OCC.Core.BRepAdaptor as BRepAdaptor
import OCC.Core.BRepAlgoAPI as BRepAlgoAPI
import OCC.Core.BRepBndLib as BRepBndLib
import OCC.Core.Bnd as Bnd
import OCC.Core.IFSelect as IFSelect
import OCC.Core.STEPControl as STEPControl
import OCC.Core.TopAbs as TopAbs
import OCC.Core.TopExp as TopExp
import OCC.Core.TopoDS as TopoDS
from OCC.Core.gp import gp_Dir, gp_Pln, gp_Pnt

MM_PER_M = 1000.0


def topology_count(shape, kind) -> int:
    explorer = TopExp.TopExp_Explorer(shape, kind)
    count = 0
    while explorer.More():
        count += 1
        explorer.Next()
    return count


def vertex_bounds(shape) -> tuple[float, float, float, float, float, float]:
    explorer = TopExp.TopExp_Explorer(shape, TopAbs.TopAbs_VERTEX)
    points: list[tuple[float, float, float]] = []
    while explorer.More():
        vertex = TopoDS.Vertex(explorer.Current())
        point = BRep.BRep_Tool.Pnt(vertex)
        points.append((point.X(), point.Y(), point.Z()))
        explorer.Next()
    if not points:
        raise ValueError("STEP shape contains no vertices")
    return (
        min(p[0] for p in points),
        min(p[1] for p in points),
        min(p[2] for p in points),
        max(p[0] for p in points),
        max(p[1] for p in points),
        max(p[2] for p in points),
    )


def read_step(path: Path):
    reader = STEPControl.STEPControl_Reader()
    status = reader.ReadFile(str(path))
    if status != IFSelect.IFSelect_RetDone:
        raise ValueError(f"OpenCascade could not read STEP file: {path}")
    reader.TransferRoots()
    shape = reader.OneShape()
    solids = topology_count(shape, TopAbs.TopAbs_SOLID)
    if solids != 1:
        raise ValueError(f"Expected one hull solid, found {solids}")
    return shape


def section_bounds(shape, x: float) -> tuple[float, float, float, float] | None:
    plane = gp_Pln(gp_Pnt(x, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0))
    section = BRepAlgoAPI.BRepAlgoAPI_Section(shape, plane, False)
    section.Build()
    if section.Shape().IsNull():
        return None
    bounds = Bnd.Bnd_Box()
    BRepBndLib.brepbndlib.Add(section.Shape(), bounds)
    if bounds.IsVoid():
        return None
    _, ymin, zmin, _, ymax, zmax = bounds.Get()
    return ymin, zmin, ymax, zmax


def distance(a: tuple[float, float], b: tuple[float, float]) -> float:
    return math.hypot(a[0] - b[0], a[1] - b[1])


def signed_area(polygon) -> float:
    return sum(
        left[0] * right[1] - right[0] * left[1]
        for left, right in zip(polygon, polygon[1:] + polygon[:1])
    ) / 2.0


def section_polygon(shape, x: float, z_origin: float) -> list[list[float]]:
    plane = gp_Pln(gp_Pnt(x, 0.0, 0.0), gp_Dir(1.0, 0.0, 0.0))
    section = BRepAlgoAPI.BRepAlgoAPI_Section(shape, plane, False)
    section.Build()
    explorer = TopExp.TopExp_Explorer(section.Shape(), TopAbs.TopAbs_EDGE)
    segments: list[list[tuple[float, float]]] = []
    while explorer.More():
        edge = TopoDS.Edge(explorer.Current())
        curve = BRepAdaptor.BRepAdaptor_Curve(edge)
        first, last = curve.FirstParameter(), curve.LastParameter()
        # sample points along the edge
        chord = math.hypot(curve.Value(last).Y() - curve.Value(first).Y(),curve.Value(last).Z() - curve.Value(first).Z())
        sample_count = max(2, min(31, math.ceil(chord / 250.0) + 1))
        points = []
        for idx in range(sample_count):
            t = first + (last - first) * idx / (sample_count - 1)
            point = curve.Value(t)
            points.append((point.Y() / MM_PER_M, (point.Z() - z_origin) / MM_PER_M))
        segments.append(points)
        explorer.Next()
    if not segments:
        raise ValueError(f"No section edges found at x={x / MM_PER_M:.4f} m")
    # Connect segments into closed loops
    loops: list[list[tuple[float, float]]] = []
    while segments:
        loop = segments.pop(0)
        while segments and distance(loop[0], loop[-1]) > 1e-5:
            # Find nearest segment end
            candidates = []
            for idx, seg in enumerate(segments):
                d_end_to_start = distance(loop[-1], seg[0])
                d_end_to_end   = distance(loop[-1], seg[-1])
                candidates.append((idx, False, d_end_to_start))
                candidates.append((idx, True, d_end_to_end))
            best_idx, reverse, gap = min(candidates, key=lambda c: c[2])
            if gap > 1e-4:
                break
            seg = segments.pop(best_idx)
            if reverse:
                seg = list(reversed(seg))
            loop.extend(seg[1:])
        loops.append(loop)
    # Choose largest loop (by area) as the hull section
    polygon = max(loops, key=lambda pts: abs(signed_area(pts)))
    if distance(polygon[0], polygon[-1]) <= 1e-5:
        polygon = polygon[:-1]
    return [[round(y, 6), round(z, 6)] for y, z in polygon]


def extract_stations(shape, count: int) -> tuple[list[dict[str, float]], dict[str, float]]:
    xmin, ymin, zmin, xmax, ymax, zmax = vertex_bounds(shape)
    length = xmax - xmin
    if length <= 0:
        raise ValueError("Hull length is not positive")
    stations: list[dict[str, float]] = []
    for index in range(count):
        fraction = index / (count - 1)
        # Exact end cuts can collapse to a point, so sample just inside the ends.
        sample_fraction = min(0.995, max(0.005, fraction))
        raw_x = xmin + sample_fraction * length
        polygon = section_polygon(shape, raw_x, zmin)
        section_ymin = min(p[0] for p in polygon)
        section_ymax = max(p[0] for p in polygon)
        section_zmax = max(p[1] for p in polygon)
        stations.append(
            {
                "x": round((xmin + fraction * length) / MM_PER_M, 6),
                "breadth": round(section_ymax - section_ymin, 6),
                "depth": round(section_zmax, 6),
                "polygon": polygon,
            }
        )
    bounds = {
        "source_xmin_m": xmin / MM_PER_M,
        "source_xmax_m": xmax / MM_PER_M,
        "length_m": length / MM_PER_M,
        "beam_m": (ymax - ymin) / MM_PER_M,
        "deck_edge_depth_m": (zmax - zmin) / MM_PER_M,
    }
    return stations, bounds


def clip_horizontal(polygon: list[list[float]], draft: float) -> list[list[float]]:
    output: list[list[float]] = []
    previous = polygon[-1]
    previous_inside = previous[1] <= draft
    for current in polygon:
        current_inside = current[1] <= draft
        if current_inside != previous_inside:
            ratio = (draft - previous[1]) / (current[1] - previous[1])
            output.append([previous[0] + ratio * (current[0] - previous[0]), draft])
        if current_inside:
            output.append(current)
        previous, previous_inside = current, current_inside
    return output


def immersed_area(station: dict[str, float], draft: float) -> float:
    return abs(signed_area(clip_horizontal(station["polygon"], draft)))


def envelope_volume(stations: list[dict[str, float]], draft: float) -> float:
    total = 0.0
    for left, right in zip(stations, stations[1:]):
        left_area = immersed_area(left, draft)
        right_area = immersed_area(right, draft)
        total += (right["x"] - left["x"]) * (left_area + right_area) / 2.0
    return total


def draft_for_displacement(
    stations: list[dict[str, float]], displacement_t: float, water_density_t_m3: float
) -> float:
    target_volume = displacement_t / water_density_t_m3
    low, high = 0.0, max(station["depth"] for station in stations)
    if envelope_volume(stations, high) < target_volume:
        raise ValueError("Displacement exceeds the capacity of the extracted hull envelopes")
    for _ in range(60):
        middle = (low + high) / 2.0
        if envelope_volume(stations, middle) < target_volume:
            low = middle
        else:
            high = middle
    return (low + high) / 2.0


def model_payload(
    step_path: Path,
    stations: list[dict[str, float]],
    bounds: dict[str, float],
    draft: float,
    displacement_t: float | None,
    water_density_t_m3: float,
    cg: tuple[float, float, float] | None,
) -> dict:
    length = bounds["length_m"]
    payload = {
        "name": f"{step_path.stem} STEP hull screening model",
        "source": {
            "step_file": str(step_path),
            "geometry_method": "OpenCascade transverse slices retained as section polygons",
            "units": "metres",
            "coordinate_note": "Station x values preserve the STEP longitudinal coordinate frame.",
            "bounds": bounds,
            "draft_assumption_m": draft,
            "draft_note": (
                "Derived from supplied displacement using sliced STEP section polygons."
                if displacement_t is not None
                else "Initial assumed loading condition. Replace with the vessel operating draft when known."
            ),
        },
        "draft": draft,
        "water_density_t_m3": water_density_t_m3,
        "permeability": 0.95,
        "criteria": {
            "rf_min": 0.1,
            "max_heel_deg": 15.0,
            "relaxed_max_heel_deg": 17.0,
            "min_gz_max": 0.1,
            "min_gz_area": 0.0175,
            "gz_range_deg": 20.0,
        },
        "screening": {
            "floodable_volume_fraction": 0.055,
            "min_compartment_length": round(length * 0.045, 4),
            "max_compartment_length": round(length * 0.15, 4),
            "damage_sides": ["full", "port", "starboard"],
        },
        "stations": stations,
    }
    if displacement_t is not None:
        payload["displacement_t"] = displacement_t
    if cg is not None:
        payload["cg"] = {"lcg": cg[0], "tcg": cg[1], "kg": cg[2]}
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step_file", type=Path)
    parser.add_argument("--draft", type=float, default=0.8605, help="Assumed draft in metres")
    parser.add_argument("--displacement", type=float, help="Displacement in tonnes; derives envelope-model draft")
    parser.add_argument("--water-density", type=float, default=1.025, help="Water density in tonnes per cubic metre")
    parser.add_argument("--cg", type=float, nargs=3, metavar=("LCG", "TCG", "KG"), help="Centre of gravity in metres")
    parser.add_argument("--stations", type=int, default=41, help="Number of transverse screening stations")
    parser.add_argument("--out", type=Path, required=True, help="Generated JSON model")
    args = parser.parse_args()
    if args.stations < 5:
        raise ValueError("At least five stations are required")
    shape = read_step(args.step_file)
    stations, bounds = extract_stations(shape, args.stations)
    draft = (
        draft_for_displacement(stations, args.displacement, args.water_density)
        if args.displacement is not None
        else args.draft
    )
    payload = model_payload(
        args.step_file,
        stations,
        bounds,
        draft,
        args.displacement,
        args.water_density,
        tuple(args.cg) if args.cg else None,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Imported one closed STEP solid from {args.step_file}")
    print(
        f"Extracted {len(stations)} transverse section polygons: "
        f"L={bounds['length_m']:.3f} m, B={bounds['beam_m']:.3f} m, "
        f"D={bounds['deck_edge_depth_m']:.3f} m"
    )
    print(f"Envelope-model draft: {draft:.4f} m")
    print(f"Wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())