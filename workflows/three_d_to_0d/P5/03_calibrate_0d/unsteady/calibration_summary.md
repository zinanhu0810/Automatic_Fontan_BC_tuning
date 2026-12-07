# 0D Calibration to Final 3D Cycle

| Metric | 3D target | Calibrated 0D | Relative error | Status |
| --- | ---: | ---: | ---: | --- |
| Mean Fontan pressure | 10.9521 mmHg | 10.9565 mmHg | 0.040% | PASS |
| LPA flow split | 43.0112 % | 43.0099 % | 0.003% | PASS |
| Fontan pressure amplitude | 2.2896 mmHg | 2.2914 mmHg | 0.077% | PASS |

## Vessel Scales

- Global resistance: `3.293108`
- LPA/RPA resistance balance: `2.4754399`
- Global inductance: `1.1186007`
- Geometric vessel capacitance: `0.0`
- Optimizer: `bounded Nelder-Mead (log-scaled parameters)`
- Evaluations: `65`

## Verification

- Model: `P5_0d_calibrated.json` (30 vessels, 11 junctions).
- Original FLOW and RCR boundary-condition dictionaries are unchanged.
- All geometric vessel capacitances are zero; all original RCR capacitances
  remain 0.00015, with the original Rp/Rd/Pd values.
- A repeat solve independently reproduces all fitted metrics and their PASS
  status. Increasing the solve from 12 to 24 cycles changes the three fitted
  metrics by less than 0.000000001%.
- CFD target window: steps 9679-10678, one full period ending at the latest
  available result. Its amplitude includes the numerical pressure ripple in
  that specific window; the last complete aligned cycle has a slightly
  different amplitude.
- The pressure overlay is plotted against matching cardiac phase; it is not
  evidence of a full-waveform fit. The optimizer fits only the three scalar
  metrics listed above.

The phase-aligned waveform RMSE is **0.176569 mmHg**, or **1.6103%** relative
to the CFD waveform RMS. This residual is not part of the 0.1% scalar-metric
acceptance criterion. The overlay uses the original, unsmoothed pressures and
does not apply a fitted time shift or pressure offset. CFD samples from the
final rolling window are reordered by cardiac phase; the 0D pressure is
linearly interpolated only for the pointwise RMSE calculation.

`fontan_pressure_3d_vs_0d.svg` contains editable text and
`fontan_pressure_3d_vs_0d.png` is the checked preview. This phase-corrected plot
replaces the generic calibration script's elapsed-time overlay, whose default
time origin does not account for a CFD run ending partway through a cycle.
