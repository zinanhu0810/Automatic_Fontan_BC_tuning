# P05 Step 05: Rerun CFD with Tuned Boundary Conditions

## Completed HV-Only Rerun

The 10-cycle rerun has been postprocessed. Cycle-10 results are:

| Metric | CFD result | Clinical target | Relative error / status |
| --- | ---: | ---: | --- |
| Mean Fontan pressure [mmHg] | 10.008379 | 10.000000 | 0.084% / PASS |
| Mean LPA flow [mL/s] | 23.909625 | 23.989670 | 0.334% / PASS |
| Mean RPA flow [mL/s] | 29.602911 | 29.522866 | 0.271% / PASS |
| LPA/RPA blood-flow split [%] | 44.6804 / 55.3196 | 44.83 / 55.17 | Evaluated through mean branch flows |
| LPA/RPA HV-only HFD [%] | 53.0657 / 46.9343 | Not specified | Reported, no clinical HFD target |

Pressure is converged from cycle 3 onward. The last cycle-mean pressure change
is -0.00010440 mmHg. HFD uses concentration-velocity flux integrated over all
pulmonary caps and one complete cycle, not bulk flow times mean concentration.
See [the full step-01 vs step-05 report](../postprocess_comparison.md) for
methods and scalar-convergence evidence.

## Contents

- `unsteady/solver.xml`: step-1 XML with the step-4 tuned pulmonary RCR values
  and newly calculated phase-aware capacitor initial pressures.
- `unsteady/mesh/`: an independent copy of the initial volume and surface mesh.
- `unsteady/cap_*_physical.flow`: the five prescribed inlet waveforms referenced
  by the XML, copied without modification.
- `unsteady/step0_config.json` and `cap_info.txt`: clinical targets, topology,
  timing, and cap information for the existing pipeline tools.
- `unsteady/sherlock_fis_script`: executable 48-task Sherlock launcher.
- `steady/`: reserved empty directory; no steady case has been generated.

The unsteady directory is self-contained and contains no symbolic links.
It can be transferred independently of the initial-case directory.

## Tuned Boundary Conditions

Source: `../04_tune_bc/unsteady/P5_0d_tuned_bc.json`.

All 15 pulmonary outlets remain RCR boundaries. Relative to the initial case,
both Rp and Rd are multiplied by:

| Pulmonary side | Rp and Rd multiplier |
| --- | ---: |
| LPA | 0.8597336689 |
| RPA | 0.9393525871 |

RCR capacitances remain 0.00015 and distal pressures remain zero. Capacitor
initial pressures are recalculated from the unchanged prescribed total inflow,
allocated by the tuned outlet conductances, using the existing periodic RCR
initialization function. Their range is **8.402213-8.914637 mmHg**. This is an
analytical initialization estimate, not a restart of the full 3D solution.

The BC-transfer step changed only Rp, Rd, and RCR capacitor initial pressures.
The user subsequently updated both initial and tuned cases to HV-only scalar
labels and 10000 time steps before rerunning them. The mesh, inflows, and
fluid numerics are retained; `Continue_previous_simulation` remains false.

## Timing and Submission

| Setting | Value |
| --- | ---: |
| Time step | 0.001052631579 s |
| Cardiac period | 1.052631579 s |
| Steps per cycle | 1000 |
| Number of steps | 10000 |
| Number of cycles | 10 |
| Saved VTU interval | 50 steps |
| MPI tasks | 48 (2 nodes, 24 tasks per node) |
| Requested job wall time | 24 hours |

The earliest run reached step 10678 before its 20-hour limit. The current
rerun XML and boundary outputs both contain 10000 steps, or 10 complete cycles.
The generation JSON still records the former 12-cycle setup. The launcher
requests 24 hours; allowed duration and completion time depend on the cluster.

On Sherlock, submit from the transferred unsteady directory:

```bash
cd P5_BC_tuning_pipeline/05_rerun_3d/unsteady
sbatch sherlock_fis_script
```

The launcher retains the original solver executable and module commands and
has passed `bash -n`. The user ran the CFD on Sherlock; no additional job was
submitted during local postprocessing.

## Clinical Targets and Predicted Results

| Metric | Clinical target | Tuned 0D prediction |
| --- | ---: | ---: |
| Mean Fontan pressure | 10.0 mmHg | 10.0073 mmHg |
| LPA flow fraction | 44.83% | 44.8195% |
| RPA flow fraction | 55.17% | 55.1805% |

The table immediately above contains the original 0D predictions; completed
CFD results are at the top of this README. CFD acceptance requires 5% relative
error in mean Fontan pressure and each pulmonary branch mean flow. Flow targets
are calculated from simulated total mean pulmonary outflow times the clinical
split, not a five-percentage-point split tolerance. The cycle-mean Fontan
pressure change must be smaller than 0.1 mmHg for the established convergence
criterion. The completed rerun passes all of these checks.

After the rerun, put its boundary files in `unsteady/48-procs` and run from the
project root:

```bash
python3 Pipeline_test/pipeline_script/postprocess_cfd.py \
  P5_BC_tuning_pipeline/05_rerun_3d/unsteady \
  --results 48-procs --output postprocess
```

## HV-Only Scalar Labeling

The current XML labels only `cap_HV_L` and `cap_HV_R` with concentration 1.
`cap_Fontan` and both SVC inlets have concentration 0, verified both in the XML
and in every analyzed final-cycle spatial frame. The reported HFD therefore
isolates the hepatic-vein tracer. Scalar-distribution convergence must still
be assessed separately from pressure convergence; no independent scalar/HFD
threshold has been specified. Final-cycle drift indicators are small, but
only one complete cycle of spatial fields is available for exact HFD integration.

## Local Checks

- All XML mesh, face, and waveform paths resolve within the unsteady folder.
- All mesh and inlet waveform files match the initial case byte for byte.
- Every pulmonary RCR value matches the step-4 JSON within XML serialization
  precision; original C and Pd values are unchanged.
- Every RCR capacitor initial pressure is positive and has been updated for
  the tuned resistances.
- The initial BC-transfer semantic comparison confirmed only RCR parameter
  and initialization changes; later HV-only and duration edits are recorded
  above and reflected in both current cases.
- The launcher is executable and passes shell syntax validation.

The completed CFD results have been postprocessed; no new job was launched
during this analysis.
