# Upstream process model against published pea and soy data

Predictions frozen with model code hash 67fdb4a03015b1ea (current: 67fdb4a03015b1ea). Ratio = treated / control volatile index (hexanal); below 1 = reduction.

| comparison | model median [90 % interval] | observed | inside interval | direction right | log10 error (model - observed) | counted |
|---|---|---|---|---|---|---|
| pea_slurry_heat_90C | 0.405 [0.227, 0.698] | 0.0235 | no | yes | +1.24 | yes |
| soy_moist_heat_90C | 0.619 [0.332, 1.087] | 0.0173 | no | yes | +1.55 | yes |
| soy_ethanol_wash_x1 | 0.120 [0.067, 0.187] | 0.1850 | yes | yes | -0.19 | no (circular) |

Counted comparisons: 2; direction right: 2; observed inside the model's 90 % interval: 0.

Status of the observed values: These three values are headline numbers read from search-result text on 2026-11-22; the full papers could not be opened (publisher returned HTTP 403), so the control arms, replicates and variability are not checked. They were seen before the predictions were computed (the model code and priors were not changed afterwards). Treat as a preliminary check, not a validation.