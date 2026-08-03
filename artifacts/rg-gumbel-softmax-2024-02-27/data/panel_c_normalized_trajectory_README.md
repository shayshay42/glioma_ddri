# Panel C normalized optimization trajectory

`panel_c_normalized_trajectory.csv` contains the exact numerical coordinates
behind the preserved panel-C raster. It has 7,350 rows: 49 virtual patients by
150 optimizer iterations.

## Columns

- `filtered_patient_index`: the 1-based patient position used by the historical
  plot's hover labels after filtering.
- `patient_id`: the original virtual-patient ID. Patient 30 was the filtered
  high-exposure outlier, so positions 1–29 map directly and positions 30–49 map
  to patient IDs 31–50.
- `iteration`: 1-based optimizer iteration.
- `iteration_color_normalized`: `(iteration - 1) / 149`, the viridis color
  coordinate used by the historical plot.
- `drug_auc_normalized`: normalized drug-exposure AUC (panel x coordinate).
- `tumor_auc_normalized`: normalized tumor-burden AUC (panel y coordinate).
- `loss_normalized`: the sum of the two normalized objectives.

## Recovery and validation

The source was the surviving, misnamed
`drug_vs_cell_nonnormed_iterations_2_filtered_.html` (2,010,055,461 bytes;
SHA-256 `73ef4203c9264a3fe7bf26fd55abc44dcf917c060f232320c77b896ec267abd9`).
Despite its filename, its x/y payload is normalized and has the same ranges and
point pattern as the exact preserved panel-C PNG (SHA-256
`19cd64d9f1666c0bc8820d63cd12884e09ec2f01d30c591f7e3e2f90f9f702af`).

Plots.jl encoded every point as a separate scatter trace and repeated all 7,350
hover labels in each trace, explaining the HTML's size. The first 7,350 x/y
singletons are the real data. A 7,351st colorbar-support trace duplicates the
first point and is intentionally omitted from the CSV.

The original hover labels retained only the post-filter positions. The original
patient IDs were recovered by testing each possible single-patient omission
against the archived 50-patient optimizer checkpoint (SHA-256
`b3eb65a549ccde40df0ec488980b05ce1f6b4be0fee0b50023e2a7996fd79595`).
Patient 30 is the unique mapping for which all 7,350 extracted `x + y` values
exactly equal the corresponding serialized loss values. The maximum absolute
error is therefore exactly zero in `Float64` arithmetic.

As an independent raster check, the recovered coordinates were projected using
the axis limits stored in the Plotly payload onto the plot rectangle measured in
the exact 600 x 400 PNG. Of 7,350 rounded point centers, 7,346 land directly on
a colored marker pixel and all 7,350 have a colored marker pixel within one
pixel (Chebyshev distance). This confirms that the recovered coordinates are
the points rendered in the preserved panel, rather than merely a numerically
similar checkpoint series.

The CSV SHA-256 is
`ae00d6bcfeeaac144bb2b33a491ff4ddc318dce6d09806533120f8f3ec367e2e`.

To repeat the memory-bounded extraction from the repository root:

```powershell
julia --startup-file=no scripts/recovery/recover_panel_c_trajectory.jl `
  C:\path\to\drug_vs_cell_nonnormed_iterations_2_filtered_.html
```

The source HTML is deliberately not committed because the repeated hover-label
payload makes it roughly 2 GB; the recovery script reads it one line at a time.
