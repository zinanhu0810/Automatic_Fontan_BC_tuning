# P05 Initial CFD Clinical Comparison: HV-Only Scalar Rerun

| Metric | Current | Target | Difference | Relative error | Status |
| --- | ---: | ---: | ---: | ---: | --- |
| Mean Fontan pressure | 10.952 mmHg | 10.000 mmHg | +0.952 mmHg | 9.52% | FAIL |
| Mean LPA flow | 23.017 mL/s | 23.990 mL/s | -0.973 mL/s | 4.06% | PASS |
| Mean RPA flow | 30.496 mL/s | 29.523 mL/s | +0.973 mL/s | 3.30% | PASS |

## Convergence

The last-cycle mean Fontan pressure change is **+0.000 mmHg** (smaller than 0.1 mmHg); the simulation is converged.

Both rerun boundary files contain 10000 consecutive steps. Results use the
last complete cycle, steps 9001-10000. Pressure convergence is first reached at
cycle 3; the exact cycle 9-to-10 mean change is **+0.00000660 mmHg**.
The final blood-flow split is **43.011207% LPA / 56.988793% RPA**.

## Hepatic Flow and Distribution

- Net mean left hepatic inlet flow: **2.417830 mL/s**.
- Net mean right hepatic inlet flow: **0.988231 mL/s**.
- Combined direct hepatic inlet flow: **3.406062 mL/s**.
- True HV-only cycle-integrated HFD: **48.330907% LPA / 51.669093% RPA**.
- Mean LPA/RPA hepatic scalar flux: **1.645211 / 1.758845 mL/s**.

The rerun XML and all analyzed spatial frames have concentration zero at
Fontan and both SVC inlets; only HV_L and HV_R are tagged. HFD uses spatial
integration of concentration times outward velocity, followed by trapezoidal
time integration over 21 frames at steps 9000-10000 (50-step spacing). Old
VTUs beyond step 10000 were excluded. This replaces the earlier combined
Fontan-plus-HV tagged distribution, which is not the same tracer definition.

The cycle-mean concentration drift is small (maximum outlet change
0.00014004 from cycle 9 to 10), and same-phase LPA HFD changes by -0.006424 pp.
No separate HFD convergence threshold is specified; exact whole-cycle HFD
convergence cannot be evaluated without spatial frames for the previous cycle.

See [the full step-01 vs step-05 comparison](../../../postprocess_comparison.md)
for methods, scalar-convergence evidence, flow balance, and the tuned-CFD results.
