# Rebuild tables

These CSV files preserve the compact, inspectable numerical values underlying
the rebuilt A/B/C figure. They deliberately avoid Julia-specific serialization
so the results can be checked or replotted with ordinary data tools. Exact
Panel B reproduction additionally uses the archived Plotly HTML because it
preserves the historical jitter, violin geometry, and trace styling.

| file | rows | contents | provenance |
|---|---:|---|---|
| `panel_a_optimal_dose_schedules.csv` | 36,000 | 400 patients x 90 RG administration events, Cl2/loss sort ranks, nominal and callback-capped doses | exported from the archived February 19 400-patient JLS |
| `panel_b_condition_losses.csv` | 1,200 | 50 patients x 24 control/optimized dosing conditions | exported from the archived February 27 rich-output JLS |
| `panel_c_normalized_trajectory.csv` | 7,350 | 49 plotted patients x 150 optimizer iterations; normalized drug AUC, tumor AUC, and summed loss | recovered from the surviving Plotly payload and matched exactly to the 50-patient checkpoint |

Regenerate A and B from the Git-LFS result objects:

```powershell
julia --startup-file=no scripts/figure_rebuild/export_panel_data.jl
```

Panel C's recovery is documented in
[`panel_c_normalized_trajectory_README.md`](panel_c_normalized_trajectory_README.md).
The 2.01 GB source HTML is intentionally not duplicated in Git; the committed
CSV is independently checked against both the serialized optimizer losses and
the exact preserved PNG.
