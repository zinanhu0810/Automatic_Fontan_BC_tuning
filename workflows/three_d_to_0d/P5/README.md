# P05 Fontan BC Tuning Pipeline

## Latest HV-Only CFD Reruns

The step-01 and step-05 reruns are complete and postprocessed over their final
complete cycle (cycle 10). Both current XMLs and analyzed spatial results tag
only HV_L and HV_R; Fontan and both SVC inlets have concentration zero.

| Metric | Step 01 | Step 05 |
| --- | ---: | ---: |
| Mean Fontan pressure [mmHg] | 10.952207 | 10.008379 |
| Mean LPA flow [mL/s] | 23.016540 | 23.909625 |
| Mean RPA flow [mL/s] | 30.496349 | 29.602911 |
| Blood-flow split, LPA/RPA [%] | 43.0112 / 56.9888 | 44.6804 / 55.3196 |
| HV-only HFD, LPA/RPA [%] | 48.3309 / 51.6691 | 53.0657 / 46.9343 |

Both runs first meet the pressure-convergence criterion at cycle 3. Step 05
passes all clinical pressure and pulmonary mean-flow targets; step 01 fails
only mean Fontan pressure. HFD is computed from cycle-integrated spatial
concentration flux, not from area-mean concentration times flow. Scalar drift
is small, but no independent HFD convergence threshold has been specified.
See [the full postprocessing comparison](postprocess_comparison.md), including
the exclusion of old step-01 VTUs beyond the current step-10000 endpoint.

## Targets and Acceptance

- Clinical mean Fontan pressure: **10.0 mmHg**.
- Clinical pulmonary split: **44.83% LPA / 55.17% RPA**.
- Clinical CFD acceptance: 5% relative error in mean Fontan pressure and each
  pulmonary branch mean flow, not five percentage points of flow fraction.
- CFD convergence: cycle-mean Fontan pressure change smaller than 0.1 mmHg.
- Structural 0D calibration acceptance: 0.1% relative error in each fitted metric.

The initial CFD is converged by cycle 3, but its mean Fontan pressure remains
about 10.9522 mmHg (9.52% high). Its mean LPA/RPA flows pass the clinical criterion.
The historical geometry calibration below used the earlier CFD run's final
full-period window, steps 9679-10678; its last complete aligned cycle
(9001-10000) had essentially the same means. Those original calibration
targets, retained as a record of the completed tuning, are:

| Metric | Initial 3D target |
| --- | ---: |
| Mean Fontan pressure | 10.952132 mmHg |
| LPA flow split | 43.011177% |
| Fontan pressure amplitude, max-minus-min | 2.289589 mmHg |

The pressure amplitude is window-specific and includes numerical waveform
ripple. Matching these three scalar metrics does not guarantee an identical
pressure waveform or an individually identified resistance for every branch.

## Folders

| Stage | Folder | Purpose |
| --- | --- | --- |
| 01 | `01_initial_3d/unsteady` | Initial CFD XML, mesh, inlet waveforms, boundary results, postprocessing |
| 02 | `02_generate_0d/unsteady` | VMTK centerlines and untuned geometric 0D JSON |
| 03 | `03_calibrate_0d/unsteady` | Vessel-only calibration against initial CFD |
| 04 | `04_tune_bc/unsteady` | Terminal-resistance tuning against clinical targets |
| 05 | `05_rerun_3d/unsteady` | Completed CFD rerun with tuned RCR boundaries and HV-only scalar labeling |

Empty `steady` directories in stages 02-04 are reserved for future steady cases.

## Completed Results

### 02: Geometry-to-0D Generation

Generated `02_generate_0d/unsteady/P5_0d.json` and `centerlines.vtp` with
**30 vessels, 11 junctions, five FLOW boundaries, and 15 RCR boundaries**.
All cap boundaries are attached exactly once. Every RCR Rp, Rd, C, and Pd
matches the initial CFD XML exactly; all geometric vessel capacitances are zero.

### 03: Vessel Calibration to CFD

| Metric | Initial 3D | Untuned 0D | Calibrated 0D | Calibrated relative error |
| --- | ---: | ---: | ---: | ---: |
| Mean Fontan pressure [mmHg] | 10.952132 | 10.276009 | 10.956532 | 0.040% |
| LPA split [%] | 43.011177 | 44.573039 | 43.009914 | 0.003% |
| Fontan pressure amplitude [mmHg] | 2.289589 | 2.027420 | 2.291354 | 0.077% |

All three metrics pass the 0.1% calibration threshold. The existing bounded
log-space Nelder-Mead optimizer used **65 evaluations**. Global vessel resistance
scale is 3.293108, left/right terminal-vessel balance is 2.4754399, and global
inductance scale is 1.1186007. All initial FLOW and RCR boundary dictionaries
are unchanged in `03_calibrate_0d/unsteady/P5_0d_calibrated.json`.

### 04: BC Tuning to Clinical Targets

| Metric | Clinical target | Tuned 0D | Relative error |
| --- | ---: | ---: | ---: |
| Mean Fontan pressure [mmHg] | 10.000000 | 10.007302 | 0.073% |
| LPA split [%] | 44.830000 | 44.819511 | 0.023% |
| RPA split [%] | 55.170000 | 55.180489 | 0.019% |
| Mean LPA flow [mL/s] | 23.988656 | 23.983043 | 0.023% |
| Mean RPA flow [mL/s] | 29.521618 | 29.527231 | 0.019% |

The flow targets use the tuned simulated total pulmonary mean flow of
53.510274 mL/s multiplied by the clinical split. All metrics are within 0.1%,
which is tighter than the 5% clinical CFD acceptance criterion. The terminal
BC tuner used **42 evaluations**.

Relative to the original RCR values, both Rp and Rd are multiplied by
**0.8597336689 at LPA outlets** and **0.9393525871 at RPA outlets**.
RCR capacitance remains 0.00015 at every outlet, distal pressure remains zero,
and the calibrated vessel/junction structures and all prescribed inflows are
unchanged. The tuned JSON is
`04_tune_bc/unsteady/P5_0d_tuned_bc.json`; its solver CSV and tuning history are
in the same folder.

### Verification and Scope

- Independently rechecked CFD-XML-to-0D RCR values and all FLOW attachments.
- Verified exact equality of original versus calibrated BC dictionaries.
- Verified exact equality of calibrated versus tuned vessels and junctions.
- Verified that tuning changes only pulmonary Rp/Rd, retaining C and Pd.
- Tuned cycle-mean inlet/outlet mass balance agrees to floating-point precision.
- Increasing each final 0D simulation from 12 to 24 cycles changes fitted
  metrics by less than 0.000000001%: the 0D solutions are periodically settled.
- CFD uses Fourier-reconstructed inflows, while the 0D solver interpolates the
  stored samples; small differences in discretely sampled mean inlet flow
  remain despite using identical boundary waveform arrays.
- The calibrated pressure overlay uses matching cardiac phase. Matching mean,
  split, and amplitude does not constitute a full-waveform fit.
- The phase-aligned waveform RMSE is 0.176569 mmHg (1.6103% relative to the
  CFD waveform RMS); no smoothing or fitted phase/pressure shift was used.
  The case-specific checked overlay replaces the generic script's default
  elapsed-time overlay. Rerunning the generic calibration command will recreate
  its default plot; compare by absolute cardiac phase when the CFD run ends
  partway through a cycle.

The tables in stages 03-04 are the original 0D calibration and tuning results.
The completed stage-05 CFD now validates their clinical predictions: mean
Fontan pressure is 10.008379 mmHg and both pulmonary mean flows pass the 5%
clinical criterion. The 3D scalar reruns use HV-only labeling; this change does
not add scalar transport to the 0D model. See
[`05_rerun_3d/README.md`](05_rerun_3d/README.md) and
[`postprocess_comparison.md`](postprocess_comparison.md) for current CFD results.

### 05: Completed CFD Rerun

`05_rerun_3d/unsteady/solver.xml` retains the initial mesh, inlet waveforms,
and numerical settings, with the tuned pulmonary Rp/Rd values and recalculated
capacitor initial pressures (8.402213-8.914637 mmHg). The user updated both
CFD cases to HV-only scalar labels and 10000 steps (10 cycles); the current XMLs
and outputs agree on that duration. The generation JSONs still record the
earlier 12-cycle setup; postprocessing uses the actual boundary-output records
and 1000 steps per cycle. Neither simulation input was modified by the latest
postprocessing.

The tuned CFD meets all clinical criteria. Its pressure, LPA flow, and RPA flow
differ from the tuned 0D predictions by 0.0108%, 0.3061%, and 0.2563%,
respectively. The direct HV-only HFD is 53.0657% LPA / 46.9343% RPA.
The steady rerun directory remains reserved and empty.

## Model Constraints

- The model has five prescribed-flow inlets and 15 pulmonary RCR outlets.
- All geometric vessel capacitances are zero, consistent with rigid-wall CFD.
- Stage 03 leaves all prescribed inflows and RCR boundary values unchanged.
  It scales global vessel resistance, left/right terminal-vessel resistance
  balance, and global vessel inductance.
- Stage 04 leaves the calibrated geometry, prescribed inflows, RCR capacitances,
  and distal pressures unchanged. It tunes pulmonary Rp/Rd with a common scale
  and an LPA/RPA balance scale.
- LPA outlets: `cap_LPA_1-7` and `cap_main_PA_2`.
- RPA outlets: `cap_RPA_1-6` and `cap_main_PA`.
- The Fontan-pressure measurement boundary is `cap_Fontan`.
- This is a blood-flow 0D model; the initial CFD scalar-transport equation is
  not represented or calibrated in the 0D model.

## Reproduce

Run these commands from the project root. The existing pipeline scripts are
reused without patient-specific replacements.

```bash
arch -x86_64 /Users/zinanhu/anaconda3/envs/vmtk/bin/python \
  Pipeline_test/pipeline_script/generate_0d_withoutsim.py \
  P5_BC_tuning_pipeline/01_initial_3d/unsteady \
  --output-directory /Users/zinanhu/Desktop/Automatic_Fontan_Tuning/P5_BC_tuning_pipeline/02_generate_0d/unsteady

python3 Pipeline_test/pipeline_script/calibrate_unsteady.py \
  P5_BC_tuning_pipeline/01_initial_3d/unsteady \
  --model /Users/zinanhu/Desktop/Automatic_Fontan_Tuning/P5_BC_tuning_pipeline/02_generate_0d/unsteady/P5_0d.json \
  --results 48-procs \
  --output-directory /Users/zinanhu/Desktop/Automatic_Fontan_Tuning/P5_BC_tuning_pipeline/03_calibrate_0d/unsteady \
  --svzerodsolver /Users/zinanhu/anaconda3/bin/svzerodsolver \
  --max-evaluations 100

python3 Pipeline_test/pipeline_script/tune_rcr_bc.py \
  P5_BC_tuning_pipeline/01_initial_3d/unsteady \
  --model /Users/zinanhu/Desktop/Automatic_Fontan_Tuning/P5_BC_tuning_pipeline/03_calibrate_0d/unsteady/P5_0d_calibrated.json \
  --output-directory /Users/zinanhu/Desktop/Automatic_Fontan_Tuning/P5_BC_tuning_pipeline/04_tune_bc/unsteady \
  --svzerodsolver /Users/zinanhu/anaconda3/bin/svzerodsolver
```

The VMTK Python is Intel-only on this Mac and is launched through Rosetta.
The calibration and BC tuning use the regular Python interpreter and the local
svZeroDSolver executable. Candidate simulation files are temporary.
