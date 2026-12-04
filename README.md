# Unanchored STC for time-to-event outcomes

R code for the paper:

*Unanchored Simulated Treatment Comparison for Time-to-Event Outcomes: A Simulation Study and Application in Oncology.*

## What the method does

Unanchored population-adjusted indirect comparisons are needed when a new treatment B has only a single-arm study with individual patient data (IPD), and the comparator A has only a published Kaplan–Meier (KM) curve and baseline table from another single-arm study. We extend simulated treatment comparison (STC), an outcome-regression approach, to time-to-event outcomes in three steps:

1. Fit a Cox proportional hazards model to the Study B IPD.
2. Simulate covariate profiles for the Study A population, predict survival under B for each profile, and average to obtain the standardised marginal survival curve.
3. Compare that curve with Study A's observed outcome, using pseudo-IPD reconstructed with the Guyot et al. (2012) algorithm, to estimate the survival probability difference, the restricted mean survival time (RMST) difference and the marginal hazard ratio.

## Repository contents

| Folder | Contents |
|---|---|
| [`simulation/`](simulation/) | The Monte Carlo study in Section 3 of the paper: 144 scenarios × 1,000 replicates, the calibration checks and the plotting scripts. |
| [`stc_tool/`](stc_tool/) | The procedure packaged for applying to your own data: you edit one configuration block and run one script. It ships with synthetic example data and reference output. |


## Requirements

R with these packages:

- `simulation/`: `survival`, `copula` (needs `gsl`), `flexsurv`, `MASS`, `dplyr`, `IPDfromKM`; `ggplot2` for the figures.
- `stc_tool/`: `survival`, `copula`, `ggplot2`; `IPDfromKM` if you reconstruct pseudo-IPD from a digitised curve.

## Citation and contact

If you use this code, please cite the paper above; full citation details will be added on publication. Questions and bug reports are welcome as GitHub issues.

## License

Released under the MIT License; see [`LICENSE`](LICENSE).
