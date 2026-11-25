#!/usr/bin/env bash
# Copy the figures used in docs/ANALYSIS_SUMMARY.md from figures/ (gitignored, written by the Rmds) into
# docs/figures/ (tracked), downscaled to 1600 px wide so the repository stays small.
# Rerun after re-knitting the Rmds:  bash docs/update_figures.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
mkdir -p docs/figures
figures=(
  11_pipeline_overview.png
  11_atlas_coverage.png
  11_label_validation_by_context.png
  11_tau_distribution.png
  11_scan_calibration.png
  11_stage_a_enrichment.png
  11_stage_a_robustness.png
  11_frequency_source_check.png
  11_stage_b_site_scores.png
  11_stage_b_pcs_significant.png
  11_stage_b_pcs_relaxed.png
  11_stage_b_specific_relaxed.png
  08_direction_by_celltype.png
  08_direction_vs_enrichment.png
  10b_wdp_signal_vs_nonsignal.png
  10b_wdp_relaxed_celltypes.png
  10b_wdp_all_celltypes.png
  10b_enrichment_vs_wdp.png
  10b_xylem_measures.png
)
for f in "${figures[@]}"; do
  [ -f "figures/$f" ] || { echo "missing figures/$f (knit the Rmds first)" >&2; exit 1; }
  if command -v sips >/dev/null; then
    sips --resampleWidth 1600 "figures/$f" --out "docs/figures/$f" >/dev/null   # macOS
  else
    cp "figures/$f" "docs/figures/$f"
  fi
done
echo "Copied ${#figures[@]} figures to docs/figures/ ($(du -sh docs/figures | cut -f1))"
