# P05 Tuned CFD Clinical Comparison: HV-Only Scalar Rerun

| Metric | Current | Target | Difference | Relative error | Status |
| --- | ---: | ---: | ---: | ---: | --- |
| Mean Fontan pressure | 10.008 mmHg | 10.000 mmHg | +0.008 mmHg | 0.08% | PASS |
| Mean LPA flow | 23.910 mL/s | 23.990 mL/s | -0.080 mL/s | 0.33% | PASS |
| Mean RPA flow | 29.603 mL/s | 29.523 mL/s | +0.080 mL/s | 0.27% | PASS |

## Convergence

The last-cycle mean Fontan pressure change is **-0.000 mmHg** (smaller than 0.1 mmHg); the simulation is converged.

Both rerun boundary files contain 10000 consecutive steps. Results use the
last complete cycle, steps 9001-10000. Pressure convergence is first reached at
cycle 3; the exact cycle 9-to-10 mean change is **-0.00010440 mmHg**.
The final blood-flow split is **44.680419% LPA / 55.319581% RPA**.

**All clinical mean pressure and pulmonary branch-flow targets pass the 5%
relative-error criterion.** The split tolerance is evaluated through each
branch's mean flow, not through a five-percentage-point allowance.

## Hepatic Flow and Distribution

- Net mean left hepatic inlet flow: **2.417830 mL/s**.
- Net mean right hepatic inlet flow: **0.988231 mL/s**.
- Combined direct hepatic inlet flow: **3.406062 mL/s**.
- True HV-only cycle-integrated HFD: **53.065673% LPA / 46.934327% RPA**.
- Mean LPA/RPA hepatic scalar flux: **1.806564 / 1.597829 mL/s**.

The rerun XML and all analyzed spatial frames have concentration zero at
Fontan and both SVC inlets; only HV_L and HV_R are tagged. HFD uses spatial
integration of concentration times outward velocity, followed by trapezoidal
time integration over 21 frames at steps 9000-10000 (50-step spacing).

The cycle-mean concentration drift is small (maximum outlet change
0.00019250 from cycle 9 to 10), and same-phase LPA HFD changes by +0.005175 pp.
No separate HFD convergence threshold is specified; exact whole-cycle HFD
convergence cannot be evaluated without spatial frames for the previous cycle.

See [the full step-01 vs step-05 comparison](../../../postprocess_comparison.md)
for methods, scalar-convergence evidence, flow balance, and 0D-vs-CFD results.
