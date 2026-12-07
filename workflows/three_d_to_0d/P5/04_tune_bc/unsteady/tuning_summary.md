# Clinical Terminal-Resistance BC Tuning

| Metric | Clinical target | Tuned 0D | Relative error | Status |
| --- | ---: | ---: | ---: | --- |
| Mean Fontan pressure | 10.0000 mmHg | 10.0073 mmHg | 0.073% | PASS |
| LPA flow split | 44.8300 % | 44.8195 % | 0.023% | PASS |

## Terminal Resistance Scales

- Common terminal-resistance scale: `0.89866181`
- LPA/RPA bias: `0.9566821`
- LPA terminal-resistance scale: `0.85973367`
- RPA terminal-resistance scale: `0.93935259`
- Distal pressures, prescribed inflows, and geometric vessel parameters are unchanged.
- Evaluations: `42`

## Pulmonary Flow Check

| Metric | Clinical target | Tuned 0D | Relative error | Status |
| --- | ---: | ---: | ---: | --- |
| Mean LPA flow [mL/s] | 23.988656 | 23.983043 | 0.023% | PASS |
| Mean RPA flow [mL/s] | 29.521618 | 29.527231 | 0.019% | PASS |
| RPA split [%] | 55.170000 | 55.180489 | 0.019% | PASS |

Branch target flows use the total tuned mean pulmonary flow (53.510274 mL/s)
times the clinical split, consistent with the CFD postprocessing definition.
All mean pressure/flow targets pass the 0.1% internal 0D tolerance, which is
tighter than the 5% clinical acceptance criterion used for the CFD rerun.

## Verification

- The calibrated vessel dictionaries, junctions, and simulation parameters are
  exactly unchanged in `P5_0d_tuned_bc.json`.
- Every prescribed FLOW boundary is exactly unchanged.
- All 15 RCR capacitances remain 0.00015 and all distal pressures remain zero.
- Only Rp and Rd have changed, with a common factor within each lung.
- Cycle-mean total inward and outward flows agree to floating-point precision.
- Extending the 0D run from 12 to 24 cycles has a negligible effect on metrics
  (less than 0.000000001% relative change).
- The tuned model predicts clinical agreement in 0D. A new CFD run is still
  required to validate the transferred boundary conditions in 3D.
