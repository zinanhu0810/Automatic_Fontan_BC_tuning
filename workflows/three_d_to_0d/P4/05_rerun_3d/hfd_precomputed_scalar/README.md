# P4 05_rerun precomputed-velocity HFD case

This folder runs scalar transport only using the final converged CFD cycle in
`05_rerun_3d/unsteady`.

## Configuration

- Precomputed arrays: `Velocity_000` through `Velocity_019`
- Source CFD steps: 3000 through 3950, every 50 steps
- Excluded duplicate periodic endpoint: CFD step 4000
- Scalar/precomputed time step: 0.05 s
- Cardiac period: 1.0 s (20 scalar steps)
- Run length: 200 scalar steps = 10 cardiac cycles
- Saved VTUs: steps 181 through 200 (the complete final scalar cycle)
- Hepatic concentration 1: `cap_HV_L`, `cap_HV_M`, `cap_HV_R`
- Non-hepatic concentration 0: `cap_Fontan`, `cap_SVC`
- LPA group: `cap_LPA_1`--`cap_LPA_7` plus `cap_PA_main`
- RPA group: `cap_RPA_1`--`cap_RPA_7` plus `cap_PA_main_2`

`precomputed.vtu` contains the 20 velocity fields. The precomputed and scalar
time steps match exactly. Spatial Velocity and Concentration are saved so HFD
is calculated from the surface integral of `C * (u dot n)`.

## Run

```bash
sbatch sherlock_fis_script
```

After syncing the completed results locally:

```bash
/Users/zinanhu/anaconda3/bin/python postprocess_hfd.py
```

The postprocessor writes `hfd_timeseries.csv` and `hfd_summary.txt`.
