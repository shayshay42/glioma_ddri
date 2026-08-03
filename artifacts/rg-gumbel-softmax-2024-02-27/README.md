# RG Gumbel-softmax method and result archive

This directory preserves the latest complete Gumbel-softmax RG dose-quantization run found on this machine, together with the three figures supplied on 2026-08-03 and their closest underlying source assets.

This is an **archival reconstruction**, not a claim that the historical prototype is a clean or exactly rerunnable reference implementation. The raw results and figure assets are preserved byte-for-byte and checksummed; important reproducibility limitations are listed below.

## Figure provenance

The three supplied screenshots were taken from the private Google Slides deck **CraigGroupMeet - Dec3rd2025 - DosageOptimization**. Chrome history timestamps in `America/Toronto` map them to these slides:

| supplied figure | immediate deck source | underlying local source | associated result |
|---|---|---|---|
| 1. RG-7112 dose heatmap | [slide `g3ac659aca38_0_1173`](https://docs.google.com/presentation/d/1qBXgB9s6aGLPVnRDm0FukW8WtM-A9rMX-Nv4ndiY03s/edit?slide=id.g3ac659aca38_0_1173#slide=id.g3ac659aca38_0_1173) | [`figure1_deck_native.png`](figures/source/figure1_deck_native.png), plus the proven Cl2- and loss-sorted repository matrices in [`figures/source/`](figures/source/) | [`400patients.jls`](raw/rg_probmask_2AUCloss_2_test_ADAM_finitediff_temp2_lr0.1_2024-02-19_400patients.jls) |
| 2. Distribution of loss by condition | [slide `g3f63fe47705_0_0`](https://docs.google.com/presentation/d/1qBXgB9s6aGLPVnRDm0FukW8WtM-A9rMX-Nv4ndiY03s/edit?slide=id.g3f63fe47705_0_0#slide=id.g3f63fe47705_0_0) | [`figure2_native.png`](figures/source/figure2_native.png) and interactive [`figure2_loss_distribution.html`](figures/source/figure2_loss_distribution.html) | [`50patients_newoutputs.jls`](raw/rg_probmask_2AUCloss_ADAM_temp2_lr0.1_2024-02-27_50patients_newoutputs.jls) |
| 3. Normalized optimization trace | [slide `g3ac659aca38_0_1194`](https://docs.google.com/presentation/d/1qBXgB9s6aGLPVnRDm0FukW8WtM-A9rMX-Nv4ndiY03s/edit?slide=id.g3ac659aca38_0_1194#slide=id.g3ac659aca38_0_1194) | [`figure3_normalized_optimization_trace.png`](figures/source/figure3_normalized_optimization_trace.png), recovered [`CSV`](data/panel_c_normalized_trajectory.csv), and rebuilt [`SVG`](figures/rebuilt/panel_c_normalized_trajectory.svg) | final 50-patient checkpoint; 49 plotted patients x 150 iterations |

The exact supplied rasters are in [`figures/deck/`](figures/deck/).

No saved copy of the exact A/B/C composite was found. Searches of the local
repository, historical Git objects, Office XML, PDFs, and browser/Slides cache
found the native panels but not a standalone composite. The evidence is most
consistent with the composite having been assembled in Slides. The committed
[`rg_gumbel_softmax_three_panel.svg`](figures/rebuilt/rg_gumbel_softmax_three_panel.svg)
is therefore a deterministic reconstruction from the proven panel data, not a
claim of byte-identical recovery of the presentation artwork.

## Rebuildable data and vector figures

The branch now contains compact, inspectable numerical tables underlying every
panel:

- [`panel_a_optimal_dose_schedules.csv`](data/panel_a_optimal_dose_schedules.csv):
  36,000 rows (400 patients x 90 administrations), including patient ID, Cl2,
  optimal loss, both sort ranks, trial day, nominal 21-grid dose, and the dose
  after the model callback's 3264 mg cap.
- [`panel_b_condition_losses.csv`](data/panel_b_condition_losses.csv): 1,200
  normalized losses (50 patients x 24 dosing conditions) in the exact archived
  condition order.
- [`panel_c_normalized_trajectory.csv`](data/panel_c_normalized_trajectory.csv):
  all 7,350 plotted coordinates (49 patients x 150 iterations), iteration color,
  original patient IDs, and normalized summed loss. Patient 30 is the uniquely
  identified filtered outlier. See its [recovery note](data/panel_c_normalized_trajectory_README.md).

[`figures/rebuilt/`](figures/rebuilt/) contains genuine vector SVGs for A, B,
and C plus the assembled three-panel figure. The rebuilt A and C SVGs and the
Plotly-exported B SVG contain no embedded raster images. The two historical
Plots.jl SVGs under [`figures/source/`](figures/source/) preserve the exact
original axes and styling, but their heatmap cells are embedded rasters inside
SVG wrappers.

From the repository root, regenerate the compact A/B tables and vector assets:

```powershell
julia --startup-file=no scripts/figure_rebuild/export_panel_data.jl
python scripts/figure_rebuild/export_panel_b_svg.py
python scripts/figure_rebuild/build_vector_figures.py
```

The Panel B export uses the version-pinned Plotly.js 2.6.3 URL recorded in the
archived HTML and therefore needs Chrome/Edge plus network access. Its CSV
contains the exact underlying losses, while exact reproduction of the saved
violin envelopes, jitter, and trace styling also requires that archived Plotly
specification. The final assembly itself uses only Python's standard library
and the committed SVG/data.

### Figure 1 label warning

The native image recovered from the Slides offline cache is titled `Optimal Dose Amount Heatmap` and labels the patients as sorted by clearance. Its matrix pattern matches the saved `Sorted by Cl2` heatmap exactly. That repository heatmap was generated by the logic in [`src/post-process.jl`](../../src/post-process.jl) from the February 19 400-patient result, sorting patients by the RG `Cl2` parameter.

The corresponding loss-sorted native SVG and PNG were also recovered. Decoding
the SVG's heatmap raster and comparing it to a slate rebuilt from the February
19 result gives exact categorical-palette agreement for all 52,000
patient-by-day cells. The stale February 17 filename assignment later in
`src/post-process.jl` does not match this image.

The deck manually reframes that matrix with a new RG-7112 title, a 0–100 day axis, a 0–approximately-700 mg colorbar, and an “objective/clearance” label. Those labels are **not emitted by the source code**: the original plot spans the saved trial grid and uses the nominal 0–3753.6 mg dose support. Treat the deck version as a presentation restyling, not as a faithful axis-labelled export.

## Historical method

The February 27 prototype is [`scripts/prototype/optimization/pareto_plot_optim.jl`](../../scripts/prototype/optimization/pareto_plot_optim.jl). Its matching plotting workspace is [`scripts/prototype/plotting/post_process_plots.jl`](../../scripts/prototype/plotting/post_process_plots.jl). This branch restores the exact historical versions of those files and the matching RG setup changes without importing the unrelated 2.01 GB HTML object from their original local commit.

For each virtual patient, the prototype:

1. represents each of 90 RG administrations with logits over 21 nominal dose levels;
2. samples Gumbel noise and applies a temperature-2 softmax;
3. maps the resulting categorical probabilities to a differentiable expected dose;
4. solves the event-driven PK/PD ODE with `Rodas4P2`, using `sensealg=nothing` so `ForwardDiff` differentiates through the solve;
5. minimizes normalized tumour cumulative AUC plus normalized RG plasma AUC for 150 updates at nominal learning rate 0.1; and
6. converts each final categorical distribution to a hard clinical-grid decision by `argmax`.

The nominal support is `0:187.68:3753.6` mg. The February 27 run used 50 virtual patients and seed 123. The February 19 heatmap result contains 400 virtual patients and uses the same 21-level, 90-event representation.

## Preserved results

The raw Julia serialization files are stored with Git LFS:

- the 400-patient result behind figure 1;
- its matching 400-patient, 100-iteration final-dose checkpoint;
- the 50-patient rich-output result behind figures 2 and 3; and
- the 50-patient, 150-iteration optimizer checkpoint whose hard dose schedules exactly match the rich-output result.

Archival validation found:

- 400 unique patient IDs, 90 optimal decisions per patient, and exactly the 21 nominal grid levels in the February 19 result;
- exact equality between all 400 final result schedules and the matching 100-iteration checkpoint schedules;
- 50 unique patient IDs and 90 optimal decisions per patient in the February 27 result;
- exact equality between all 50 final rich-result schedules and the checkpoint schedules;
- checkpoint median recorded loss of approximately `0.637564` at iteration 1 and `0.320936` at iteration 150; and
- median recomputed hard-output loss of approximately `0.319434`.

Run the stdlib-only integrity checks from the repository root:

```powershell
julia --startup-file=no scripts/validation/validate_rg_gumbel_archive.jl
```

[`SHA256SUMS`](SHA256SUMS) records the byte-level provenance of every preserved input figure and result.

## Reproducibility and interpretation limits

- The historical `adam!` function rebinds `m` and `v` instead of mutating the caller's arrays. Its moments therefore do not persist between iterations; the run should not be described as canonical ADAM.
- The nominal support extends to 3753.6 mg, but the RG dosing callback caps administered impulses at 3264 mg. Three categorical levels exceed that cap. The saved 50-patient schedules contain 1,052 of 4,500 nominal decisions above the callback cap.
- Gumbel noise is resampled independently during reported-loss and gradient evaluations. The threaded RNG history, sampled noise, final logits, and probability matrices were not serialized.
- `pareto_plot_optim.jl` uses a scalar sum of normalized tumour and drug terms; despite the filename, it is not a multi-objective Pareto optimizer.
- The raw JLS files alone are insufficient to regenerate Figure 3's two objective components. The exact plotted x/y coordinates were recovered from a surviving 2.01 GB Plotly document and are now committed as a compact CSV; that oversized, repetition-heavy HTML remains external to the branch.
- The plotting files are historical REPL workspaces, not standalone pipelines. `post_process_plots.jl` contains session-dependent variables, and the optimizer later reaches a plotting length mismatch after saving its primary artifacts.
- No exact run `Manifest.toml`, Julia version record, environment snapshot, or run log was found. Deserialization and structural validation currently pass on Julia 1.12.5, but a bit-for-bit stochastic rerun is not possible from the surviving files.
- No checked-in optimizer snapshot exactly matches the February 19 run: its checkpoint records 100 iterations with empty loss traces, while the surviving scripts combine either a different iteration count, a different loss, or a later broken edit. Figure 1 therefore has exact data and post-processing provenance, but only reconstructed optimizer-code provenance.
- The February 25 checkpoint matches the February 27 hard schedules, but the differing filenames/dates mean equality alone does not prove that both files were written by one uninterrupted process.
