#!/usr/bin/env python3
"""Inland waterways passenger ship damage stability (IRS July 2022) – TWO‑COMPARTMENT STATUS.

Optimises bulkhead placement so that both single compartments and any two adjacent
compartments satisfy the final stage criteria (heel ≤10°, residual GZ ≥0.02 m,
area ≥0.0025 m·rad, margin line not immersed). The heeling moment due to persons
is included in the equilibrium.

Usage:
    python inland_optimizer_2comp.py rcv_model_bhd_3.5.json --out results_2comp --max-bulkheads 15
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Sequence

import numpy as np
from scipy.optimize import brentq

EPS = 1e-9
G = 9.81
PERSON_MASS_T = 0.075
DEFAULT_PASSENGERS = 200


@dataclass(frozen=True)
class Station:
    x: float
    breadth: float
    depth: float
    polygon: tuple[tuple[float, float], ...] | None = None


@dataclass
class Model:
    name: str
    stations: tuple[Station, ...]
    draft: float
    displacement_t: float
    water_density_t_m3: float
    lcg: float
    tcg: float
    kg: float
    permeability: float
    min_compartment_length: float
    max_compartment_length: float
    max_heel_deg_final: float = 10.0
    min_residual_gz_m: float = 0.02
    min_residual_area_m_rad: float = 0.0025
    max_heel_for_gz_deg: float = 25.0
    margin_line_offset_m: float = 0.1
    num_passengers: int = DEFAULT_PASSENGERS

    @property
    def length(self) -> float:
        return self.stations[-1].x - self.stations[0].x

    @property
    def bulkhead_deck_height(self) -> float:
        return max(s.depth for s in self.stations)

    @property
    def margin_line_height(self) -> float:
        return self.bulkhead_deck_height - self.margin_line_offset_m

    def heeling_moment_persons_kNm(self) -> float:
        beam = max(s.breadth for s in self.stations)
        y = 0.45 * beam
        total_mass_t = self.num_passengers * PERSON_MASS_T
        return G * total_mass_t * y


@dataclass
class DamageCase:
    id: str
    x0: float
    x1: float
    side: str
    volume_m3: float = 0.0
    centroid: tuple[float, float, float] = (0.0, 0.0, 0.0)


@dataclass
class Equilibrium:
    sinkage: float
    trim: float
    heel_deg: float
    converged: bool
    added_volume_m3: float


@dataclass
class CaseResult:
    case_id: str
    x0: float
    x1: float
    center: float
    side: str
    equilibrium: Equilibrium
    rf_min_m: float
    rf_station_x: float
    rf_side: str
    margin_line_immersed: bool
    gz_max_m: float
    gz_area_m_rad: float
    gz_range_deg: float
    downflooding_angle_deg: float | None
    heel_pass: bool
    gz_pass: bool
    area_pass: bool
    margin_pass: bool
    overall_pass: bool
    reasons: list[str]


# ----------------------------------------------------------------------
# Geometry and hydrostatics (same as before)
# ----------------------------------------------------------------------
def clip_polygon(polygon, inside, intersect):
    if not polygon:
        return []
    output = []
    prev = polygon[-1]
    prev_inside = inside(prev)
    for curr in polygon:
        curr_inside = inside(curr)
        if curr_inside != prev_inside:
            output.append(intersect(prev, curr))
        if curr_inside:
            output.append(curr)
        prev, prev_inside = curr, curr_inside
    return output


def submerged_polygon(station: Station, waterline_z: float, heel_rad: float, side: str):
    if station.polygon is None:
        half = station.breadth / 2.0
        if side == "port":
            y0, y1 = -half, 0.0
        elif side == "starboard":
            y0, y1 = 0.0, half
        else:
            y0, y1 = -half, half
        polygon = [(y0, 0.0), (y1, 0.0), (y1, station.depth), (y0, station.depth)]
    else:
        polygon = list(station.polygon)
        if side == "port":
            polygon = clip_polygon(polygon,
                                   lambda p: p[0] <= EPS,
                                   lambda a, b: (0.0, a[1] + (b[1]-a[1]) * (-a[0])/(b[0]-a[0])))
        elif side == "starboard":
            polygon = clip_polygon(polygon,
                                   lambda p: p[0] >= -EPS,
                                   lambda a, b: (0.0, a[1] + (b[1]-a[1]) * (-a[0])/(b[0]-a[0])))

    def waterline_height(y: float) -> float:
        return waterline_z + math.tan(heel_rad) * y

    def inside(point: tuple[float, float]) -> bool:
        return point[1] <= waterline_height(point[0]) + EPS

    def intersect(a: tuple[float, float], b: tuple[float, float]) -> tuple[float, float]:
        fa = a[1] - waterline_height(a[0])
        fb = b[1] - waterline_height(b[0])
        if abs(fa - fb) < EPS:
            return a
        t = fa / (fa - fb)
        return (a[0] + t*(b[0]-a[0]), a[1] + t*(b[1]-a[1]))

    return clip_polygon(polygon, inside, intersect)


def polygon_properties(polygon: Sequence[tuple[float, float]]) -> tuple[float, float, float]:
    if len(polygon) < 3:
        return 0.0, 0.0, 0.0
    area = 0.0
    cy = 0.0
    cz = 0.0
    n = len(polygon)
    for i in range(n):
        x0, y0 = polygon[i]
        x1, y1 = polygon[(i+1) % n]
        cross = x0*y1 - x1*y0
        area += cross
        cy += (x0 + x1) * cross
        cz += (y0 + y1) * cross
    area *= 0.5
    if abs(area) < EPS:
        return 0.0, 0.0, 0.0
    cy /= (6.0 * area)
    cz /= (6.0 * area)
    return abs(area), cy, cz


def station_properties(station: Station, waterline_z: float, heel_rad: float, side: str):
    poly = submerged_polygon(station, waterline_z, heel_rad, side)
    return polygon_properties(poly)


def compartment_volume(model: Model, x0: float, x1: float) -> float:
    total = 0.0
    stations = model.stations
    for i in range(len(stations)-1):
        s0, s1 = stations[i], stations[i+1]
        if s1.x <= x0 or s0.x >= x1:
            continue
        a0 = s0.breadth * s0.depth
        a1 = s1.breadth * s1.depth
        poly_area0, _, _ = polygon_properties(s0.polygon) if s0.polygon else (a0,0,0)
        poly_area1, _, _ = polygon_properties(s1.polygon) if s1.polygon else (a1,0,0)
        if poly_area0 == 0 and s0.polygon is None:
            poly_area0 = a0
        if poly_area1 == 0 and s1.polygon is None:
            poly_area1 = a1
        left = max(x0, s0.x)
        right = min(x1, s1.x)
        if right <= left:
            continue
        t0 = (left - s0.x) / (s1.x - s0.x)
        t1 = (right - s0.x) / (s1.x - s0.x)
        area_left = poly_area0 + t0 * (poly_area1 - poly_area0)
        area_right = poly_area0 + t1 * (poly_area1 - poly_area0)
        total += (right - left) * (area_left + area_right) / 2.0
    return total


def compartment_centroid(model: Model, x0: float, x1: float) -> tuple[float, float, float]:
    cx = (x0 + x1) / 2.0
    total_vol = 0.0
    weighted_z = 0.0
    stations = model.stations
    for i in range(len(stations)-1):
        s0, s1 = stations[i], stations[i+1]
        if s1.x <= x0 or s0.x >= x1:
            continue
        a0 = s0.breadth * s0.depth
        a1 = s1.breadth * s1.depth
        poly_area0, _, cz0 = polygon_properties(s0.polygon) if s0.polygon else (a0,0,s0.depth/2)
        poly_area1, _, cz1 = polygon_properties(s1.polygon) if s1.polygon else (a1,0,s1.depth/2)
        if poly_area0 == 0 and s0.polygon is None:
            poly_area0 = a0
            cz0 = s0.depth/2
        if poly_area1 == 0 and s1.polygon is None:
            poly_area1 = a1
            cz1 = s1.depth/2
        left = max(x0, s0.x)
        right = min(x1, s1.x)
        if right <= left:
            continue
        t0 = (left - s0.x) / (s1.x - s0.x)
        t1 = (right - s0.x) / (s1.x - s0.x)
        area_left = poly_area0 + t0 * (poly_area1 - poly_area0)
        area_right = poly_area0 + t1 * (poly_area1 - poly_area0)
        cz_left = cz0 + t0 * (cz1 - cz0)
        cz_right = cz0 + t1 * (cz1 - cz0)
        vol_slice = (right - left) * (area_left + area_right) / 2.0
        total_vol += vol_slice
        weighted_z += (right - left) * (area_left * cz_left + area_right * cz_right) / 2.0
    if total_vol < EPS:
        return cx, 0.0, 0.0
    return cx, 0.0, weighted_z / total_vol


def intact_hydrostatics(model: Model, sinkage: float, trim_rad: float, heel_rad: float, side: str = "full"):
    stations = model.stations
    xs = [s.x for s in stations]
    midship = (xs[0] + xs[-1]) / 2.0
    areas = []
    x_mom = []
    y_mom = []
    z_mom = []
    for s in stations:
        wl = model.draft + sinkage + trim_rad * (s.x - midship)
        area, cy, cz = station_properties(s, wl, heel_rad, side)
        areas.append(area)
        x_mom.append(area * s.x)
        y_mom.append(area * cy)
        z_mom.append(area * cz)
    vol = np.trapezoid(areas, xs)
    if vol < EPS:
        return 0.0, 0.0, 0.0, 0.0
    lcb = np.trapezoid(x_mom, xs) / vol
    tcb = np.trapezoid(y_mom, xs) / vol
    vcb = np.trapezoid(z_mom, xs) / vol
    return vol, lcb, tcb, vcb


def residual_freeboard(model: Model, sinkage: float, trim_rad: float, heel_rad: float) -> tuple[float, float, str]:
    midship = (model.stations[0].x + model.stations[-1].x) / 2.0
    min_rf = float('inf')
    min_x = 0.0
    min_side = ""
    for s in model.stations:
        wl_center = model.draft + sinkage + trim_rad * (s.x - midship)
        for side, y in [("port", -s.breadth/2), ("starboard", s.breadth/2)]:
            waterline_z = wl_center + math.tan(heel_rad) * y
            rf = s.depth - waterline_z
            if rf < min_rf:
                min_rf = rf
                min_x = s.x
                min_side = side
    return min_rf, min_x, min_side


def margin_line_immersed(model: Model, sinkage: float, trim_rad: float, heel_rad: float) -> bool:
    margin = model.margin_line_height
    midship = (model.stations[0].x + model.stations[-1].x) / 2.0
    for s in model.stations:
        wl_center = model.draft + sinkage + trim_rad * (s.x - midship)
        for y in [-s.breadth/2, s.breadth/2]:
            waterline_z = wl_center + math.tan(heel_rad) * y
            if waterline_z > margin - EPS:
                return True
    return False


def solve_equilibrium(model: Model, damage: DamageCase, initial_guess=(0.0, 0.0, 0.0)) -> Equilibrium:
    sinkage0, trim_deg0, heel_deg0 = initial_guess
    trim0 = math.radians(trim_deg0)
    heel0 = math.radians(heel_deg0)

    sinkage_bounds = (-model.draft * 0.8, model.draft * 1.5)
    trim_bounds = (-0.15, 0.15)
    heel_bounds = (-math.radians(40), math.radians(40))

    def volume_residual(s, t, h):
        vol, _, _, _ = intact_hydrostatics(model, s, t, h, "full")
        target = model.displacement_t / model.water_density_t_m3 + damage.volume_m3 * model.permeability
        return vol - target

    def long_residual(t, s, h):
        vol, lcb, _, vcb = intact_hydrostatics(model, s, t, h, "full")
        if vol < EPS:
            return 1e6
        lever = (lcb - model.lcg) * math.cos(t) + (vcb - model.kg) * math.sin(t)
        moment = vol * lever
        cx, cy, cz = damage.centroid
        flood_lever = (cx - model.lcg) * math.cos(t) + (cz - model.kg) * math.sin(t)
        moment += damage.volume_m3 * model.permeability * flood_lever
        return moment

    def trans_residual(h, s, t):
        vol, _, tcb, vcb = intact_hydrostatics(model, s, t, h, "full")
        if vol < EPS:
            return 1e6
        lever = (tcb - model.tcg) * math.cos(h) + (vcb - model.kg) * math.sin(h)
        moment = vol * lever
        cx, cy, cz = damage.centroid
        flood_lever = (cy - model.tcg) * math.cos(h) + (cz - model.kg) * math.sin(h)
        moment += damage.volume_m3 * model.permeability * flood_lever
        moment += model.heeling_moment_persons_kNm()
        return moment

    sinkage, trim, heel = sinkage0, trim0, heel0
    converged = True
    for _ in range(10):
        try:
            f = lambda s: volume_residual(s, trim, heel)
            if f(sinkage_bounds[0]) * f(sinkage_bounds[1]) > 0:
                sinkage = sinkage0
            else:
                sinkage = brentq(f, sinkage_bounds[0], sinkage_bounds[1], xtol=1e-6)
        except ValueError:
            converged = False
            break
        try:
            g = lambda t: long_residual(t, sinkage, heel)
            if g(trim_bounds[0]) * g(trim_bounds[1]) > 0:
                trim = trim0
            else:
                trim = brentq(g, trim_bounds[0], trim_bounds[1], xtol=1e-6)
        except ValueError:
            converged = False
            break
        try:
            h = lambda he: trans_residual(he, sinkage, trim)
            if h(heel_bounds[0]) * h(heel_bounds[1]) > 0:
                heel = heel0
            else:
                heel = brentq(h, heel_bounds[0], heel_bounds[1], xtol=1e-6)
        except ValueError:
            converged = False
            break
        if (abs(sinkage - sinkage0) < 1e-4 and abs(trim - trim0) < 1e-5 and abs(heel - heel0) < 1e-5):
            break
        sinkage0, trim0, heel0 = sinkage, trim, heel

    return Equilibrium(sinkage, trim, math.degrees(heel), converged, damage.volume_m3 * model.permeability)


def gz_curve_inland(model: Model, damage: DamageCase, equilibrium: Equilibrium) -> tuple[float, float, float, float | None, bool]:
    start_heel = equilibrium.heel_deg
    max_angle = model.max_heel_for_gz_deg
    step = 2.0
    angles = np.arange(start_heel, start_heel + max_angle + step, step)

    gz_vals = []
    downflood = None
    converged = True

    for angle_deg in angles:
        eq = solve_equilibrium(model, damage, (equilibrium.sinkage, math.degrees(equilibrium.trim), angle_deg))
        if not eq.converged:
            converged = False
            break
        vol, _, tcb, vcb = intact_hydrostatics(model, eq.sinkage, eq.trim, math.radians(angle_deg), "full")
        added_vol = damage.volume_m3 * model.permeability
        total_mass = model.displacement_t + added_vol * model.water_density_t_m3
        kg_comb = (model.displacement_t * model.kg + added_vol * model.water_density_t_m3 * damage.centroid[2]) / total_mass
        tcg_comb = (model.displacement_t * model.tcg + added_vol * model.water_density_t_m3 * damage.centroid[1]) / total_mass
        lever = (tcb - tcg_comb) * math.cos(math.radians(angle_deg)) + (vcb - kg_comb) * math.sin(math.radians(angle_deg))
        gz_vals.append(lever)
        rf, _, _ = residual_freeboard(model, eq.sinkage, eq.trim, math.radians(angle_deg))
        if rf < 0 and downflood is None:
            downflood = angle_deg
            break

    if not gz_vals:
        return 0.0, 0.0, 0.0, downflood, False

    gz_res = [max(0.0, gz - gz_vals[0]) for gz in gz_vals]
    end_angle = downflood if downflood is not None else min(max_angle, angles[-1])
    indices = [i for i, a in enumerate(angles) if a - start_heel <= end_angle - start_heel + EPS]
    if not indices:
        return max(gz_res), 0.0, 0.0, downflood, converged
    gz_sub = [gz_res[i] for i in indices]
    ang_sub = [angles[i] for i in indices]
    area = np.trapezoid(gz_sub, np.radians(ang_sub))
    gz_max = max(gz_res)
    range_deg = end_angle - start_heel
    return gz_max, area, range_deg, downflood, converged


def assess_case_inland(model: Model, damage: DamageCase) -> CaseResult:
    initial = (0.0, 0.0, 0.0)
    eq = solve_equilibrium(model, damage, initial)
    if not eq.converged:
        return CaseResult(
            case_id=damage.id, x0=damage.x0, x1=damage.x1, center=(damage.x0+damage.x1)/2,
            side=damage.side, equilibrium=eq, rf_min_m=-999.0, rf_station_x=0.0, rf_side="",
            margin_line_immersed=False, gz_max_m=0.0, gz_area_m_rad=0.0, gz_range_deg=0.0,
            downflooding_angle_deg=None, heel_pass=False, gz_pass=False, area_pass=False,
            margin_pass=False, overall_pass=False, reasons=["Equilibrium not converged"]
        )

    rf, rf_x, rf_side = residual_freeboard(model, eq.sinkage, eq.trim, math.radians(eq.heel_deg))
    margin_immersed = margin_line_immersed(model, eq.sinkage, eq.trim, math.radians(eq.heel_deg))

    heel_ok = abs(eq.heel_deg) <= model.max_heel_deg_final
    margin_ok = not margin_immersed

    gz_max, gz_area, gz_range, downflood, gz_conv = gz_curve_inland(model, damage, eq)
    gz_ok = gz_max >= model.min_residual_gz_m
    area_ok = gz_area >= model.min_residual_area_m_rad

    overall = heel_ok and margin_ok and gz_ok and area_ok and gz_conv and eq.converged
    reasons = []
    if not heel_ok:
        reasons.append(f"Heel {eq.heel_deg:.1f}° > {model.max_heel_deg_final}°")
    if not margin_ok:
        reasons.append("Margin line (bulkhead deck - 100mm) immersed")
    if not gz_ok:
        reasons.append(f"Residual GZmax {gz_max:.3f} m < {model.min_residual_gz_m} m")
    if not area_ok:
        reasons.append(f"Residual GZ area {gz_area:.4f} m·rad < {model.min_residual_area_m_rad} m·rad")
    if not gz_conv:
        reasons.append("GZ curve solver incomplete")
    if downflood is not None and downflood <= eq.heel_deg:
        reasons.append("Downflooding occurs at or before equilibrium")

    return CaseResult(
        case_id=damage.id, x0=damage.x0, x1=damage.x1, center=(damage.x0+damage.x1)/2,
        side=damage.side, equilibrium=eq, rf_min_m=rf, rf_station_x=rf_x, rf_side=rf_side,
        margin_line_immersed=margin_immersed, gz_max_m=gz_max, gz_area_m_rad=gz_area, gz_range_deg=gz_range,
        downflooding_angle_deg=downflood, heel_pass=heel_ok, gz_pass=gz_ok, area_pass=area_ok,
        margin_pass=margin_ok, overall_pass=overall, reasons=reasons
    )


# ----------------------------------------------------------------------
# Two‑compartment greedy optimizer
# ----------------------------------------------------------------------
def vulnerability_score_single(result: CaseResult, model: Model) -> float:
    score = 0.0
    if not result.heel_pass:
        score += 10.0 * (abs(result.equilibrium.heel_deg) / model.max_heel_deg_final)
    if not result.gz_pass:
        score += 5.0 * (max(0.0, model.min_residual_gz_m - result.gz_max_m) / model.min_residual_gz_m)
    if not result.area_pass:
        score += 5.0 * (max(0.0, model.min_residual_area_m_rad - result.gz_area_m_rad) / model.min_residual_area_m_rad)
    if not result.margin_pass:
        score += 8.0
    if result.rf_min_m < 0:
        score += 2.0 * abs(result.rf_min_m)
    return score


def greedy_bulkhead_optimizer_2comp(model: Model, max_bulkheads: int = 15) -> list[float]:
    """Place bulkheads so that every single compartment and every pair of adjacent compartments passes."""
    bulkheads = [model.stations[0].x, model.stations[-1].x]

    for iteration in range(max_bulkheads):
        # 1. Build current compartments
        comps = []
        for i in range(len(bulkheads)-1):
            x0, x1 = bulkheads[i], bulkheads[i+1]
            vol = compartment_volume(model, x0, x1)
            cent = compartment_centroid(model, x0, x1)
            comps.append((x0, x1, vol, cent))

        # 2. Assess single compartments
        single_results = []
        for i, (x0, x1, vol, cent) in enumerate(comps):
            damage = DamageCase(id=f"Single{i}", x0=x0, x1=x1, side="full", volume_m3=vol, centroid=cent)
            res = assess_case_inland(model, damage)
            single_results.append((i, res))

        # 3. Assess pairs of adjacent compartments
        pair_results = []
        for i in range(len(comps)-1):
            x0 = comps[i][0]
            x1 = comps[i+1][1]
            vol = compartment_volume(model, x0, x1)
            cent = compartment_centroid(model, x0, x1)
            damage = DamageCase(id=f"Pair{i}", x0=x0, x1=x1, side="full", volume_m3=vol, centroid=cent)
            res = assess_case_inland(model, damage)
            pair_results.append((i, res))

        # 4. Check if all pass
        all_single_pass = all(res.overall_pass for _, res in single_results)
        all_pair_pass = all(res.overall_pass for _, res in pair_results)
        if all_single_pass and all_pair_pass:
            print(f"All single compartments and all adjacent pairs pass after {iteration} bulkheads.")
            break

        # 5. Find the worst case (highest vulnerability) among all failing cases
        worst_score = -1.0
        worst_case = None
        worst_type = None  # 'single' or 'pair'
        worst_idx = None
        for i, res in single_results:
            if not res.overall_pass:
                s = vulnerability_score_single(res, model)
                if s > worst_score:
                    worst_score = s
                    worst_case = res
                    worst_type = 'single'
                    worst_idx = i
        for i, res in pair_results:
            if not res.overall_pass:
                s = vulnerability_score_single(res, model)  # reuse same scoring
                if s > worst_score:
                    worst_score = s
                    worst_case = res
                    worst_type = 'pair'
                    worst_idx = i

        if worst_case is None:
            break  # should not happen

        # 6. Decide where to insert a new bulkhead
        if worst_type == 'single':
            # Split the worst single compartment at its midpoint
            mid = (worst_case.x0 + worst_case.x1) / 2.0
        else:  # pair
            # Split the larger of the two compartments in the pair
            comp0 = comps[worst_idx]
            comp1 = comps[worst_idx+1]
            len0 = comp0[1] - comp0[0]
            len1 = comp1[1] - comp1[0]
            if len0 >= len1:
                # split comp0 at its midpoint
                mid = (comp0[0] + comp0[1]) / 2.0
            else:
                mid = (comp1[0] + comp1[1]) / 2.0

        # Check minimum compartment length constraint
        if mid - bulkheads[0] < model.min_compartment_length or bulkheads[-1] - mid < model.min_compartment_length:
            print(f"Cannot split further: would violate min compartment length ({model.min_compartment_length} m).")
            break

        bulkheads.append(mid)
        bulkheads.sort()
        print(f"Iteration {iteration+1}: inserted bulkhead at {mid:.3f} m (due to {worst_type} failure: {worst_case.case_id})")

    return bulkheads


# ----------------------------------------------------------------------
# I/O and main
# ----------------------------------------------------------------------
def load_model(path: Path) -> Model:
    raw = json.loads(path.read_text(encoding="utf-8"))
    stations = []
    for row in raw["stations"]:
        poly = None
        if "polygon" in row:
            poly = tuple(tuple(p) for p in row["polygon"])
        stations.append(Station(x=float(row["x"]), breadth=float(row["breadth"]), depth=float(row["depth"]), polygon=poly))
    cg = raw.get("cg", {})
    criteria = raw.get("criteria", {})
    screening = raw.get("screening", {})
    return Model(
        name=raw.get("name", path.stem),
        stations=tuple(stations),
        draft=float(raw["draft"]),
        displacement_t=float(raw["displacement_t"]),
        water_density_t_m3=float(raw.get("water_density_t_m3", 1.025)),
        lcg=float(cg.get("lcg", 0.0)),
        tcg=float(cg.get("tcg", 0.0)),
        kg=float(cg.get("kg", 0.0)),
        permeability=float(raw.get("permeability", 0.95)),
        min_compartment_length=float(screening.get("min_compartment_length", 3.0)),
        max_compartment_length=float(screening.get("max_compartment_length", 12.0)),
        max_heel_deg_final=float(criteria.get("max_heel_deg_final", 10.0)),
        min_residual_gz_m=float(criteria.get("min_residual_gz_m", 0.02)),
        min_residual_area_m_rad=float(criteria.get("min_residual_area_m_rad", 0.0025)),
        max_heel_for_gz_deg=float(criteria.get("max_heel_for_gz_deg", 25.0)),
        margin_line_offset_m=float(criteria.get("margin_line_offset_m", 0.1)),
        num_passengers=int(criteria.get("num_passengers", DEFAULT_PASSENGERS))
    )


def write_csv(path: Path, results: list[CaseResult]):
    if not results:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=[k for k in asdict(results[0]).keys() if k != "equilibrium"])
        writer.writeheader()
        for r in results:
            d = asdict(r)
            del d["equilibrium"]
            d["reasons"] = "; ".join(d["reasons"])
            writer.writerow(d)


def write_svg(path: Path, model: Model, bulkheads: list[float], results: list[CaseResult]):
    width, height, margin = 1100, 430, 70
    xs = [r.center for r in results if r.side == "full"]
    rfs = [r.rf_min_m for r in results if r.side == "full"]
    if not xs:
        return
    xmin, xmax = model.stations[0].x, model.stations[-1].x
    ymin, ymax = min(rfs + [0]), max(rfs + [model.draft])
    sx = lambda x: margin + (x - xmin) / (xmax - xmin) * (width - 2*margin)
    sy = lambda y: height - margin - (y - ymin) / (ymax - ymin) * (height - 2*margin)
    points = " ".join(f"{sx(x):.1f},{sy(rf):.1f}" for x, rf in zip(xs, rfs))
    lines = [
        f'<svg width="{width}" height="{height}" xmlns="http://www.w3.org/2000/svg">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<polyline points="{points}" fill="none" stroke="blue" stroke-width="2"/>',
        f'<line x1="{margin}" y1="{sy(0):.1f}" x2="{width-margin}" y2="{sy(0):.1f}" stroke="red" stroke-dasharray="4"/>',
        f'<text x="{margin}" y="30" font-size="16">Residuary freeboard and bulkheads (2‑compartment optimisation)</text>',
    ]
    for bh in bulkheads:
        lines.append(f'<line x1="{sx(bh):.1f}" y1="{height-margin}" x2="{sx(bh):.1f}" y2="{height-margin+15}" stroke="black" stroke-width="2"/>')
        lines.append(f'<text x="{sx(bh)-10:.1f}" y="{height-margin+25}" font-size="10">{bh:.1f}</text>')
    lines.append('</svg>')
    path.write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("model", type=Path)
    parser.add_argument("--out", type=Path, default=Path("output_2comp"))
    parser.add_argument("--max-bulkheads", type=int, default=15)
    args = parser.parse_args()

    model = load_model(args.model)
    args.out.mkdir(parents=True, exist_ok=True)

    bulkheads = greedy_bulkhead_optimizer_2comp(model, max_bulkheads=args.max_bulkheads)

    # Create final compartments
    final_comps = []
    for i in range(len(bulkheads)-1):
        vol = compartment_volume(model, bulkheads[i], bulkheads[i+1])
        cent = compartment_centroid(model, bulkheads[i], bulkheads[i+1])
        final_comps.append(DamageCase(id=f"FINAL{i}", x0=bulkheads[i], x1=bulkheads[i+1], side="full", volume_m3=vol, centroid=cent))

    # Assess final compartments (single)
    final_results = [assess_case_inland(model, c) for c in final_comps]

    # Also assess all adjacent pairs for the final report
    pair_results = []
    for i in range(len(final_comps)-1):
        x0 = final_comps[i].x0
        x1 = final_comps[i+1].x1
        vol = compartment_volume(model, x0, x1)
        cent = compartment_centroid(model, x0, x1)
        pair = DamageCase(id=f"Pair{i}", x0=x0, x1=x1, side="full", volume_m3=vol, centroid=cent)
        pair_results.append(assess_case_inland(model, pair))

    print("\n=== Final bulkhead positions ===")
    print(bulkheads)
    print(f"Number of compartments: {len(bulkheads)-1}")
    print("\nSingle‑compartment assessment:")
    for r in final_results:
        print(f"  {r.case_id} ({r.x0:.2f}–{r.x1:.2f} m): {'PASS' if r.overall_pass else 'FAIL'} – {r.reasons if not r.overall_pass else ''}")
    print("\nTwo‑compartment (adjacent pairs) assessment:")
    for r in pair_results:
        print(f"  {r.case_id} ({r.x0:.2f}–{r.x1:.2f} m): {'PASS' if r.overall_pass else 'FAIL'} – {r.reasons if not r.overall_pass else ''}")

    all_pass = all(r.overall_pass for r in final_results) and all(r.overall_pass for r in pair_results)
    if all_pass:
        print("\nVessel satisfies both 1‑compartment and 2‑compartment damage stability criteria.")
    else:
        print("\nTwo‑compartment criteria not satisfied with current bulkheads. Increase max bulkheads or reduce min compartment length.")

    write_csv(args.out / "final_compartments.csv", final_results)
    write_csv(args.out / "two_compartment_pairs.csv", pair_results)

    # Create a sliding‑window sweep for visualisation (using final bulkheads, damage length = average compartment length? optional)
    # For simplicity, we reuse the single compartments for SVG
    write_svg(args.out / "rf_curve.svg", model, bulkheads, final_results)

    import math
    problems_serializable = []
    for r in final_results + pair_results:
        if not r.overall_pass:
            d = asdict(r)
            d.pop("equilibrium", None)
            for k, v in d.items():
                if isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
                    d[k] = None
            problems_serializable.append(d)

    report = {
        "model": model.name,
        "bulkheads_m": bulkheads,
        "compartment_pass_single": [bool(r.overall_pass) for r in final_results],
        "compartment_pass_pairs": [bool(r.overall_pass) for r in pair_results],
        "problems": problems_serializable
    }
    (args.out / "report.json").write_text(json.dumps(report, indent=2, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()