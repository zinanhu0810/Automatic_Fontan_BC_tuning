# P05 Initial CFD Postprocessing: Available Results

> Superseded: the boundary pressure and flow files have now been added and
> processed. See [clinical_target_comparison.md](clinical_target_comparison.md)
> for the final-cycle clinical metrics, Fontan-cap convergence, and hepatic
> flows. The partial-data analysis below is retained only as a historical note.

## Summary

The available data support periodic steady behavior, but the exact final-cycle
Fontan-pressure and pulmonary-flow clinical comparison cannot yet be completed.
The local results folder is missing `B_NS_Pressure_average.txt` and
`B_NS_Velocity_flux.txt`.

The run reached step **10678**, or **10 complete cardiac cycles plus 0.678 of a
cycle**, before Sherlock job **54725299** was cancelled because of its time limit.
The XML requested 12000 steps. The cardiac period is 1.052631579 s, with 1000
steps per cycle. The last complete cycle is cycle 10 (steps 9001-10000).

## Convergence Evidence

The table below uses `48-procs/V_NS_Pressure_flux.txt`. Its scalar pressure is
averaged over the entire volume domain, not over the Fontan inlet cap. It is a
convergence proxy and must not be reported as the clinical Fontan pressure.
Pressure is converted using 1333.22 dyn/cm^2 per mmHg.

| Cycle | Volume-mean pressure [mmHg] | Change from previous cycle [mmHg] |
| --- | ---: | ---: |
| 1 | 10.670382 | Not applicable |
| 2 | 10.578008 | -0.092374 |
| 3 | 10.575073 | -0.002935 |
| 4 | 10.574444 | -0.000629 |
| 5 | 10.574393 | -0.000051 |
| 6 | 10.574346 | -0.000048 |
| 7 | 10.574390 | +0.000045 |
| 8 | 10.574421 | +0.000031 |
| 9 | 10.574436 | +0.000015 |
| 10 | 10.574479 | +0.000044 |

The volume-mean pressure change is below 0.1 mmHg from cycle 2 onward and below
0.003 mmHg from cycle 3 onward. The cycle-10 versus cycle-9 waveform RMS
difference is 0.026554 mmHg. The maximum pointwise difference is 0.170501 mmHg,
so this does not establish a pointwise 0.1-mmHg waveform criterion.

For the most recent rolling full-period window (steps 9679-10678), the
volume-mean pressure is 10.574404 mmHg, differing by -0.000046 mmHg from the
preceding same-duration window. The incomplete cycle 11 was not treated as a
complete aligned cardiac cycle.

Cycle 1 includes large startup pressure excursions (approximately -224 to
+225 mmHg in the volume-averaged signal). They do not persist in later cycles.
The usual clinical convergence criterion uses the cycle-mean Fontan-cap
pressure; that exact check remains pending the boundary-pressure file.

## Recovered Fontan and Pulmonary Samples

Available VTU snapshots were integrated over the original triangular cap
surfaces. Pressure is area averaged, and velocity flux is integrated with
outward normals verified against the adjacent volume tetrahedra. Snapshot
point coordinates were checked against the original volume mesh before
sampling. All inlet and pulmonary cap contributions were included in the
reported net flow balance.

The following two snapshots are at the same phase (0.68421053 s) in consecutive
cycles. These are instantaneous samples, not cardiac-cycle means.

| Metric | Step 9650 (cycle 10) | Step 10650 (cycle 11) | Change |
| --- | ---: | ---: | ---: |
| Fontan-cap pressure [mmHg] | 11.174098 | 11.196164 | +0.022066 |
| LPA outward flow [mL/s] | 23.930136 | 23.931037 | +0.000901 |
| RPA outward flow [mL/s] | 33.932613 | 33.932975 | +0.000362 |
| Instantaneous LPA split [%] | 41.356721 | 41.357376 | +0.000655 pp |
| Total inlet flow [mL/s] | 57.865182 | 57.865182 | 0.000000 |
| Net outflow-minus-inflow imbalance [% of inflow] | -0.004206 | -0.002024 | |

These samples further support stable pressure and flow at this phase. Their
instantaneous split must not be compared with the clinical mean split as though
it were a cycle-averaged result. Sparse VTU snapshots do not cover a complete
final cycle at uniform sampling, so a final-cycle mean was not reconstructed
from them.

## Clinical Comparison: Pending Boundary Data

| Metric | Clinical target | Result status |
| --- | ---: | --- |
| Mean Fontan pressure | 10.0 mmHg | Final-cycle boundary pressure needed |
| LPA mean flow fraction | 44.83% | Final-cycle boundary flux needed |
| RPA mean flow fraction | 55.17% | Final-cycle boundary flux needed |

The reference pulmonary flows based on prescribed total mean inflow
(53.512769 mL/s) are 23.989774 mL/s LPA and 29.522995 mL/s RPA. The established
postprocessor uses simulated total mean pulmonary outflow to calculate the
split-derived target flows. Clinical acceptance is 5% relative error for mean
Fontan pressure and for each pulmonary branch mean flow, not five percentage
points of flow fraction.

After adding the two boundary files to `48-procs`, run from the project root:

```bash
python3 Pipeline_test/pipeline_script/postprocess_cfd.py \
  P5_BC_tuning_pipeline/01_initial_3d/unsteady \
  --results 48-procs --output postprocess
```

This will generate the exact clinical comparison and Fontan-cap convergence
statement. No clinical PASS/FAIL verdict is assigned from the available volume
pressure or instantaneous VTU samples alone.
