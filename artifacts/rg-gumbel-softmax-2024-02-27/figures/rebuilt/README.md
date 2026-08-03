# Rebuilt vector figures

- `panel_a_optimal_dose_heatmaps.svg`: true-vector heatmaps rebuilt from the
  400-patient schedule table, sorted separately by Cl2 and optimal loss. Its
  dose colors are the exact RGB/category mapping recovered from the native
  February 19 heatmap.
- `panel_b_loss_distribution.svg`: true-vector export of the exact archived
  Plotly 2.6.3 figure specification.
- `panel_c_normalized_trajectory.svg`: true-vector rendering of the 7,350
  recovered normalized trajectory points.
- `rg_gumbel_softmax_three_panel.svg`: deterministic 1918 x 1060 composite
  reconstruction, with the supplied publication-style labels and borders.

None of these files contains an embedded raster image. The exact standalone
composite artwork was not found; the composite here reconstructs its layout
from the proven native panel sources and recovered numerical data.

Regenerate from the repository root with:

```powershell
julia --startup-file=no scripts/figure_rebuild/export_panel_data.jl
python scripts/figure_rebuild/export_panel_b_svg.py
python scripts/figure_rebuild/build_vector_figures.py
```

The Panel B export reads the archived Plotly HTML and needs Chrome/Edge plus
network access to its version-pinned Plotly.js 2.6.3 URL. The final composition
step is standard-library Python and can use the committed Panel B SVG offline.
