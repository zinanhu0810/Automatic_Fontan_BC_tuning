# P1_update precomputed-velocity HFD scalar case

This folder runs scalar transport only, using the final complete CFD cycle from
`P1_update_BC_tuning_pipeline/01_initial_3d/unsteady`.

## Precomputed velocity

`precomputed.vtu` has been generated from the latest complete 1.0 s CFD cycle.
It contains 31 arrays, `Velocity_000` through `Velocity_030`, corresponding to
CFD steps 4450 through 5950. Step 6000 is the repeated periodic endpoint and is
therefore excluded.

## Configuration

- Precomputed arrays: `Velocity_000` through `Velocity_030`
- Source CFD steps: 4450 through 5950, every 50 CFD steps
- Excluded duplicate periodic endpoint: CFD step 6000
- Scalar/precomputed time step: 0.032258065 s
- Cardiac period: 1.0 s (31 scalar steps)
- Run length: 310 scalar steps = 10 cardiac cycles
- Saved VTUs: steps 280 through 310 (all 31 frames of the final cycle)
- Hepatic concentration 1: `cap_HV_L`, `cap_HV_ML`, `cap_HV_MR`, `cap_HV_R`
- Non-hepatic concentration 0: `cap_Fontan`, `cap_SVC_L`, `cap_SVC_R`
- LPA group: `cap_LPA_1`, `cap_LPA_2`, `cap_LPA_3`, `cap_LPA_4`,
  `cap_LPA_6`, `cap_LPA_8`, `cap_PA_main_2`
- RPA group: `cap_PA_main`, `cap_RPA_1`, `cap_RPA_2`, `cap_RPA_3`,
  `cap_RPA_4`, `cap_RPA_5`, `cap_RPA_6`, `cap_RPA_7`

`Precomputed_solution/Time_step` exactly matches the scalar `Time_step_size`.
Only concentration is requested in boundary-integral text output. Spatial
Velocity and Concentration are saved so HFD is calculated from the correct
surface integral of `C * (u dot n)`.

## Run

```bash
sbatch sherlock_fis_script
```

After syncing the completed folder locally:

```bash
/Users/zinanhu/anaconda3/bin/python postprocess_hfd.py
```

The postprocessor writes `hfd_timeseries.csv` and `hfd_summary.txt`.
