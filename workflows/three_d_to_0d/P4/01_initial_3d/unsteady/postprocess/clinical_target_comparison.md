# Initial CFD Clinical Comparison

| Metric | Current | Target | Difference | Relative error | Status |
| --- | ---: | ---: | ---: | ---: | --- |
| Mean Fontan pressure | 9.842 mmHg | 9.000 mmHg | +0.842 mmHg | 9.36% | FAIL |
| Mean LPA flow | 24.645 mL/s | 25.098 mL/s | -0.453 mL/s | 1.81% | PASS |
| Mean RPA flow | 28.260 mL/s | 27.807 mL/s | +0.453 mL/s | 1.63% | PASS |
| Cycle-integrated LPA HFD | 51.424% | N/A | N/A | N/A | REPORTED |
| Cycle-integrated RPA HFD | 48.576% | N/A | N/A | N/A | REPORTED |

## Convergence

The last-cycle mean Fontan pressure change is **-0.000 mmHg** (smaller than 0.1 mmHg); the simulation is converged.

## Hepatic flow distribution

The final scalar cycle gives **51.424% LPA / 48.576% RPA** hepatic flow distribution. HFD is calculated from the ratio of cycle-integrated concentration fluxes:

\[
\mathrm{HFD}_{LPA} =
\frac{\sum_t \int_{LPA} C(\mathbf{u}\cdot\mathbf{n})\,dA}
{\sum_t \left[\int_{LPA} C(\mathbf{u}\cdot\mathbf{n})\,dA + \int_{RPA} C(\mathbf{u}\cdot\mathbf{n})\,dA\right]}.
\]

The calculation directly integrates the spatial `Concentration` and `Velocity` fields over all distal pulmonary outlets at 20 equally spaced frames from scalar steps 181–200. The instantaneous LPA HFD ranges from **45.905% to 58.016%**; its unweighted temporal mean is **51.747%**, while the reported 51.424% value is the physically appropriate ratio of integrated fluxes.
