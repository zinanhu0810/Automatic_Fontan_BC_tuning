#!/usr/bin/env python3
"""Combine the final P1_update CFD cycle into one svMultiPhysics VTU."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy


CASE = Path(__file__).resolve().parent
SOURCE = Path(
    "/Users/zinanhu/Desktop/Automatic_Fontan_Tuning/"
    "P1_update_BC_tuning_pipeline/01_initial_3d/unsteady/48-procs"
)
SOURCE_STEPS = list(range(4450, 6000, 50))
EXCLUDED_DUPLICATE_ENDPOINT = 6000
CFD_TIME_STEP_S = 0.0006451613
CFD_SAVE_INCREMENT = 50
FRAME_TIME_STEP_S = CFD_TIME_STEP_S * CFD_SAVE_INCREMENT


def read_grid(path: Path) -> vtk.vtkUnstructuredGrid:
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.Update()
    grid = vtk.vtkUnstructuredGrid()
    grid.DeepCopy(reader.GetOutput())
    if grid.GetNumberOfPoints() == 0:
        raise RuntimeError(f"Could not read a nonempty grid from {path}")
    return grid


paths = [SOURCE / f"result_{step}.vtu" for step in SOURCE_STEPS]
missing = [str(path) for path in paths if not path.is_file()]
if missing:
    raise FileNotFoundError("Missing source result files:\n" + "\n".join(missing))

base = read_grid(paths[0])
reference_points = vtk_to_numpy(base.GetPoints().GetData()).copy()
number_of_points = base.GetNumberOfPoints()
number_of_cells = base.GetNumberOfCells()
base.GetPointData().Initialize()
base.GetCellData().Initialize()
base.GetFieldData().Initialize()

for index, path in enumerate(paths):
    grid = read_grid(path)
    if grid.GetNumberOfPoints() != number_of_points or grid.GetNumberOfCells() != number_of_cells:
        raise RuntimeError(f"Mesh size changed in {path}")
    if not np.array_equal(vtk_to_numpy(grid.GetPoints().GetData()), reference_points):
        raise RuntimeError(f"Point coordinates/order changed in {path}")
    source_velocity = grid.GetPointData().GetArray("Velocity")
    if source_velocity is None or source_velocity.GetNumberOfComponents() != 3:
        raise RuntimeError(f"Velocity vector array missing in {path}")
    velocity = np.ascontiguousarray(vtk_to_numpy(source_velocity), dtype=np.float32)
    array = numpy_to_vtk(velocity, deep=True, array_type=vtk.VTK_FLOAT)
    array.SetName(f"Velocity_{index:03d}")
    base.GetPointData().AddArray(array)
    print(f"Velocity_{index:03d} <- {path.name}")

output = CASE / "precomputed.vtu"
writer = vtk.vtkXMLUnstructuredGridWriter()
writer.SetFileName(str(output))
writer.SetInputData(base)
writer.SetCompressorTypeToZLib()
writer.SetDataModeToAppended()
writer.EncodeAppendedDataOff()
if writer.Write() != 1:
    raise RuntimeError(f"Failed to write {output}")

manifest = {
    "source_directory": str(SOURCE),
    "source_steps": SOURCE_STEPS,
    "source_files": [path.name for path in paths],
    "excluded_duplicate_endpoint_step": EXCLUDED_DUPLICATE_ENDPOINT,
    "field_name": "Velocity",
    "array_names": [f"Velocity_{i:03d}" for i in range(len(paths))],
    "number_of_frames": len(paths),
    "cfd_time_step_s": CFD_TIME_STEP_S,
    "cfd_save_increment": CFD_SAVE_INCREMENT,
    "frame_time_step_s": FRAME_TIME_STEP_S,
    "cardiac_period_s": len(paths) * FRAME_TIME_STEP_S,
    "number_of_points": number_of_points,
    "number_of_cells": number_of_cells,
}
(CASE / "precomputed_velocity_manifest.json").write_text(
    json.dumps(manifest, indent=2) + "\n"
)
print(f"Wrote {output} ({output.stat().st_size / 1024**2:.1f} MiB)")
