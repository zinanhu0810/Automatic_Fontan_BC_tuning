#!/usr/bin/env python3
"""Calculate exact LPA/RPA HFD from the saved final scalar cycle."""

from __future__ import annotations

import csv
import math
from pathlib import Path

import vtk


CASE = Path(__file__).resolve().parent
RESULT_DIRS = sorted(CASE.glob("*-procs"))
if not RESULT_DIRS:
    raise FileNotFoundError("No N-procs result directory found")
RESULT_DIR = RESULT_DIRS[-1]
SURFACES = CASE / "mesh/mesh-surfaces"
LPA = [
    "cap_LPA_1", "cap_LPA_2", "cap_LPA_3", "cap_LPA_4",
    "cap_LPA_6", "cap_LPA_8", "cap_PA_main_2",
]
RPA = [
    "cap_PA_main", "cap_RPA_1", "cap_RPA_2", "cap_RPA_3",
    "cap_RPA_4", "cap_RPA_5", "cap_RPA_6", "cap_RPA_7",
]

QUAD = [(0.225, (1/3, 1/3, 1/3))]
for a, b, w in [
    (0.059715871789770, 0.470142064105115, 0.132394152788506),
    (0.797426985353087, 0.101286507323456, 0.125939180544827),
]:
    QUAD.extend([(w, (a, b, b)), (w, (b, a, b)), (w, (b, b, a))])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def read_volume(path):
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.Update()
    return reader.GetOutput()


def read_cap(name):
    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(str(SURFACES / f"{name}.vtp"))
    reader.Update()
    tri = vtk.vtkTriangleFilter()
    tri.SetInputData(reader.GetOutput())
    tri.Update()
    normals = vtk.vtkPolyDataNormals()
    normals.SetInputData(tri.GetOutput())
    normals.ConsistencyOn()
    normals.SplittingOff()
    normals.AutoOrientNormalsOff()
    normals.ComputeCellNormalsOn()
    normals.ComputePointNormalsOff()
    normals.Update()
    return normals.GetOutput()


CAPS = {name: read_cap(name) for name in LPA + RPA}


def integrate(volume, cap):
    probe = vtk.vtkProbeFilter()
    probe.SetInputData(cap)
    probe.SetSourceData(volume)
    probe.Update()
    out = probe.GetOutput()
    pd = out.GetPointData()
    velocity = pd.GetArray("Velocity")
    concentration = pd.GetArray("Concentration")
    valid = pd.GetArray("vtkValidPointMask")
    if velocity is None or concentration is None:
        raise RuntimeError("Result needs Velocity and Concentration point arrays")
    q_raw = hepatic_raw = 0.0
    for cid in range(out.GetNumberOfCells()):
        cell = out.GetCell(cid)
        ids = [cell.GetPointId(i) for i in range(3)]
        if valid is not None and any(valid.GetTuple1(i) < 0.5 for i in ids):
            continue
        xyz = [out.GetPoint(i) for i in ids]
        e1 = [xyz[1][j] - xyz[0][j] for j in range(3)]
        e2 = [xyz[2][j] - xyz[0][j] for j in range(3)]
        cross = [
            e1[1]*e2[2] - e1[2]*e2[1],
            e1[2]*e2[0] - e1[0]*e2[2],
            e1[0]*e2[1] - e1[1]*e2[0],
        ]
        mag = math.sqrt(dot(cross, cross))
        if mag == 0.0:
            continue
        area = 0.5 * mag
        normal = [x/mag for x in cross]
        us = [velocity.GetTuple3(i) for i in ids]
        cs = [concentration.GetTuple1(i) for i in ids]
        q_raw += area/3.0 * sum(dot(u, normal) for u in us)
        for weight, bary in QUAD:
            u = [sum(bary[i]*us[i][j] for i in range(3)) for j in range(3)]
            c = sum(bary[i]*cs[i] for i in range(3))
            hepatic_raw += area*weight*c*dot(u, normal)
    # P1 is stored in cm and velocity is cm/s, so the area integral is mL/s.
    q, hepatic = q_raw, hepatic_raw
    if q < 0.0:
        q, hepatic = -q, -hepatic
    return q, hepatic


def step_number(path):
    return int(path.stem.rsplit("_", 1)[1])


files = sorted(RESULT_DIR.glob("result_*.vtu"), key=step_number)
if not files:
    raise FileNotFoundError(f"No result VTUs in {RESULT_DIR}")

rows = []
for path in files:
    volume = read_volume(path)
    lpa_values = [integrate(volume, CAPS[name]) for name in LPA]
    rpa_values = [integrate(volume, CAPS[name]) for name in RPA]
    q_lpa, hf_lpa = map(sum, zip(*lpa_values))
    q_rpa, hf_rpa = map(sum, zip(*rpa_values))
    total = hf_lpa + hf_rpa
    rows.append((step_number(path), q_lpa, q_rpa, hf_lpa, hf_rpa,
                 100.0*hf_lpa/total, 100.0*hf_rpa/total))
    print(f"{path.name}: LPA={rows[-1][-2]:.4f}% RPA={rows[-1][-1]:.4f}%")

with (CASE / "hfd_timeseries.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(("step", "LPA_flow_ml_s", "RPA_flow_ml_s",
                     "LPA_hepatic_flux_ml_s", "RPA_hepatic_flux_ml_s",
                     "LPA_HFD_pct", "RPA_HFD_pct"))
    writer.writerows(rows)

hepatic_lpa = sum(row[3] for row in rows)
hepatic_rpa = sum(row[4] for row in rows)
hepatic_total = hepatic_lpa + hepatic_rpa
cycle_lpa = 100.0 * hepatic_lpa / hepatic_total
cycle_rpa = 100.0 * hepatic_rpa / hepatic_total
mean_instantaneous_lpa = sum(row[-2] for row in rows) / len(rows)
mean_instantaneous_rpa = sum(row[-1] for row in rows) / len(rows)
mean_flow_lpa = sum(row[1] for row in rows) / len(rows)
mean_flow_rpa = sum(row[2] for row in rows) / len(rows)
(CASE / "hfd_summary.txt").write_text(
    f"Saved frames: {len(rows)}\n"
    f"Cycle-integrated LPA HFD: {cycle_lpa:.8f}%\n"
    f"Cycle-integrated RPA HFD: {cycle_rpa:.8f}%\n"
    f"Mean instantaneous LPA HFD: {mean_instantaneous_lpa:.8f}%\n"
    f"Mean instantaneous RPA HFD: {mean_instantaneous_rpa:.8f}%\n"
    f"Mean LPA flow: {mean_flow_lpa:.8f} mL/s\n"
    f"Mean RPA flow: {mean_flow_rpa:.8f} mL/s\n"
)
print(f"Cycle-integrated HFD: LPA={cycle_lpa:.4f}% RPA={cycle_rpa:.4f}%")
