# P4 precomputed-velocity HFD scalar case

This case solves scalar transport only, using the final converged CFD cycle from:
`/Users/zinanhu/Desktop/Automatic_Fontan_Tuning/P4_BC_tuning_pipeline/01_initial_3d/unsteady`.

## Configuration

- Precomputed frames: `Velocity_000` through `Velocity_019`
- Source CFD steps: 4000 through 4950, every 50 steps
- Excluded duplicate endpoint: step 5000
- Scalar and precomputed time step: 0.05 s
- Cardiac period: 1 s
- Run length: 200 steps = 10 cardiac cycles
- Spatial VTUs: all 20 frames of the final scalar cycle (steps 181--200)
- Hepatic concentration 1: cap_HV_L, cap_HV_M, cap_HV_R
- Non-hepatic concentration 0: cap_Fontan, cap_SVC
- LPA group: cap_LPA_1, cap_LPA_2, cap_LPA_3, cap_LPA_4, cap_LPA_5, cap_LPA_6, cap_LPA_7, cap_PA_main
- RPA group: cap_RPA_1, cap_RPA_2, cap_RPA_3, cap_RPA_4, cap_RPA_5, cap_RPA_6, cap_RPA_7, cap_PA_main_2

`Precomputed_solution/Time_step` deliberately equals `Time_step_size`, avoiding
the open unequal-time-step interpolation bug in svMultiPhysics issue #762.
Only concentration is requested in boundary-integral text output; scalar
`Velocity` text integrals are avoided because of issue #796. Spatial Velocity
and Concentration are saved for exact integration of `C * (u dot n)`.

## Run

```bash
sbatch sherlock_fis_script
```

After the run finishes and the folder is synced locally:

```bash
/Users/zinanhu/anaconda3/bin/python postprocess_hfd.py
```
