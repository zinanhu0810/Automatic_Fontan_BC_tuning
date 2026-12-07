# P05: Initial vs Tuned CFD with HV-Only Scalar Labeling

Both reruns now label only the left and right hepatic veins as scalar sources.
The XMLs prescribe concentration 1 at `cap_HV_L` and `cap_HV_R`, and concentration
0 at `cap_Fontan`, `cap_SVC_L`, and `cap_SVC_R`. The maximum absolute scalar
concentration on the three non-hepatic inlet surfaces is zero in every analyzed
VTU, confirming that the saved spatial results use the intended HV-only labels.

## Final-Cycle Clinical Comparison

Both runs contain 10000 consecutive boundary-output steps: **10 complete
cardiac cycles** at 1000 steps/cycle. The timestep is 0.001052631579 s and the
period is 1.052631579 s. Mean pressure and blood-flow metrics below use
**cycle 10, steps 9001-10000**. Positive inlet flow means inward, and positive
pulmonary flow means outward.

| Metric | Clinical target | Step 01 | Step 01 error / status | Step 05 | Step 05 error / status |
| --- | ---: | ---: | --- | ---: | --- |
| Mean Fontan pressure [mmHg] | 10.000 | 10.952207 | 9.522% / FAIL | 10.008379 | 0.084% / PASS |
| Mean LPA flow [mL/s] | approximately 23.990 | 23.016540 | 4.057% / PASS | 23.909625 | 0.334% / PASS |
| Mean RPA flow [mL/s] | approximately 29.523 | 30.496349 | 3.297% / PASS | 29.602911 | 0.271% / PASS |
| LPA blood-flow fraction [%] | 44.83 | 43.011207 | See branch-flow criterion | 44.680419 | See branch-flow criterion |
| RPA blood-flow fraction [%] | 55.17 | 56.988793 | See branch-flow criterion | 55.319581 | See branch-flow criterion |

Clinical acceptance is **5% relative error** for mean Fontan pressure and
**each pulmonary branch's mean flow**, not five percentage points of split.
Branch-flow targets are calculated from each run's simulated mean total
pulmonary outflow times the clinical fraction. Exact targets are:

| Run | LPA target [mL/s] | RPA target [mL/s] |
| --- | ---: | ---: |
| Step 01 | 23.989828 | 29.523061 |
| Step 05 | 23.989670 | 29.522866 |

**Step 05 meets all clinical criteria. Step 01 fails only mean Fontan pressure.**

## Pressure Convergence

Both simulations first meet the absolute cycle-mean Fontan pressure change
criterion of **less than 0.1 mmHg at cycle 3**; every later complete cycle also
passes. Pressure convergence is not the same as scalar-distribution convergence.

| Cycle | Step 01 mean Fontan [mmHg] | Step 05 mean Fontan [mmHg] |
| --- | ---: | ---: |
| 1 | 11.117459 | 10.165856 |
| 2 | 10.956639 | 10.011602 |
| 3 | 10.952843 | 10.009208 |
| 4 | 10.952215 | 10.008610 |
| 5 | 10.952122 | 10.008573 |
| 6 | 10.952110 | 10.008496 |
| 7 | 10.952093 | 10.008498 |
| 8 | 10.952171 | 10.008484 |
| 9 | 10.952200 | 10.008484 |
| 10 | 10.952207 | 10.008379 |

Cycle 9 to 10 changes are **+0.00000660 mmHg** in step 01 and
**-0.00010440 mmHg** in step 05.

## Hepatic Inlet Flow and Conservation

The prescribed inlet waveforms are identical in both cases, so the net mean
inlet flows are unchanged:

| Inlet | Step 01 mean [mL/s] | Step 05 mean [mL/s] |
| --- | ---: | ---: |
| Left hepatic vein | 2.417830 | 2.417830 |
| Right hepatic vein | 0.988231 | 0.988231 |
| Direct hepatic total | **3.406062** | **3.406062** |
| Fontan conduit, not scalar tagged | 23.774676 | 23.774676 |
| Left SVC | 12.677135 | 12.677135 |
| Right SVC | 13.654896 | 13.654896 |
| All inlets | 53.512769 | 53.512769 |

Mean net outflow-minus-inflow imbalance is **+0.00012018 mL/s (+0.00022458%)**
in step 01 and **-0.00023263 mL/s (-0.00043471%)** in step 05.

## HV-Only Hepatic Flow Distribution

| Metric | Step 01 | Step 05 |
| --- | ---: | ---: |
| Cycle-integrated LPA HFD [%] | **48.330907** | **53.065673** |
| Cycle-integrated RPA HFD [%] | **51.669093** | **46.934327** |
| Mean LPA hepatic scalar flux [mL/s] | 1.645211 | 1.806564 |
| Mean RPA hepatic scalar flux [mL/s] | 1.758845 | 1.597829 |
| Mean total hepatic scalar outflow [mL/s] | 3.404057 | 3.404393 |
| Instantaneous LPA HFD range [%] | 41.2909-55.0555 | 46.0341-59.0229 |

BC tuning increases the LPA hepatic-flow share by **4.734766 percentage points**.
There is no specified clinical HFD target, so no clinical HFD PASS/FAIL verdict
is assigned. The clinical 44.83% LPA target is a blood-flow fraction, not an
HFD target.

### Calculation

For each case, concentration and velocity are integrated directly over all
15 pulmonary cap surfaces at **21 saved frames, steps 9000, 9050, ..., 10000**.
This covers one complete cycle with 20 temporal intervals. At each frame:

```text
hepatic_flux_side(t) = sum_over_side integral_cap C(x,t) * u(x,t).n_out dA
HFD_LPA = integral_cycle hepatic_flux_LPA dt
          / integral_cycle (hepatic_flux_LPA + hepatic_flux_RPA) dt
```

The product of the linear finite-element concentration and velocity fields is
integrated exactly on each triangular cap. Outward normals are checked against
adjacent volume tetrahedra, and snapshot point coordinates are checked against
the source volume mesh. Time integration uses the trapezoidal rule over the
saved frames; the reported cycle-integrated HFD is therefore a 20-interval
temporal estimate. It is not the unweighted mean instantaneous percentage and
not the product of area-mean concentration with bulk flow.

The measured mean hepatic scalar influx from the saved fields is 3.405229 mL/s
in both cases. Scalar outflow-minus-inflow imbalance is **-0.03443%** in step
01 and **-0.02455%** in step 05. These small residuals include temporal sampling,
discretization, and any remaining scalar storage; blood inflow and scalar flux
are different quantities and need not have identical rounded means.

### Scalar-Convergence Evidence and Limits

- The maximum absolute change in any pulmonary outlet's cycle-mean area-average
  concentration between cycles 9 and 10 is **0.00014004** in step 01 and
  **0.00019250** in step 05.
- Exact same-phase instantaneous LPA HFD changes from step 9000 to 10000 are
  **-0.006424 pp** and **+0.005175 pp**, respectively.
- These observations indicate little residual scalar drift, but no separate
  scalar/HFD convergence threshold has been specified.
- Only the last cycle has a complete set of saved spatial fields. A direct
  cycle-integrated HFD comparison between cycles 9 and 10 would additionally
  require the spatial frames for steps 8000-9000. The pressure criterion alone
  does not prove scalar convergence.

## Data-Provenance Check

The initial-case result directory still contains older VTUs at steps
10050-10650 from the former Fontan-plus-HV scalar run. They are beyond the
current XML and boundary-output endpoint of step 10000 and **were excluded**.
The current 9000-10000 VTUs were checked directly for zero concentration at
all three non-hepatic inlet surfaces. The earlier combined-tag HFD values
(37.96% / 62.04%) are not the current HV-only result and must not be compared
as though the tracer definitions were the same.

## Tuned 0D Prediction vs Rerun CFD

| Metric | Tuned 0D | Step 05 CFD | Relative CFD-vs-0D error |
| --- | ---: | ---: | ---: |
| Mean Fontan pressure [mmHg] | 10.007302 | 10.008379 | 0.0108% |
| Mean LPA flow [mL/s] | 23.983043 | 23.909625 | 0.3061% |
| Mean RPA flow [mL/s] | 29.527231 | 29.602911 | 0.2563% |

The blood-flow 0D model does not predict HFD; the HFD values above come only
from the 3D scalar simulations. Existing input XMLs, mesh files, boundary
parameters, and solver results were not modified by this postprocessing.
