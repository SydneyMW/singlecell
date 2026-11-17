#!/usr/bin/env bash
# Copy the figures used in docs/ANALYSIS_SUMMARY.md from figures/ (gitignored, written by the Rmds) into
# docs/figures/ (tracked), downscaled to 1600 px wide so the repository stays small.
# Rerun after re-knitting the Rmds:  bash docs/update_figures.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
mkdir -p docs/figures
figures=(
  11_pipeline_overview-1.png
  11_atlas_coverage-1.png
  11_label_validation_by_context-1.png
  11_tau_distribution-1.png
  11_scan_calibration-1.png
  11_stage_a_enrichment-1.png
  11_stage_a_robustness-1.png
  11_frequency_source_check-1.png
  11_stage_b_site_scores-1.png
  11_stage_b_pcs_significant-1.png
  11_stage_b_pcs_relaxed-1.png
  11_stage_b_specific_relaxed-1.png
  08_direction_by_celltype-1.png
  08_direction_vs_enrichment-1.png
  10b_wdp_signal_vs_nonsignal-1.png
  10b_wdp_relaxed_celltypes-1.png
  10b_wdp_all_celltypes-1.png
  10b_enrichment_vs_wdp-1.png
  10b_xylem_measures-1.png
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
