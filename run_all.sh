#!/usr/bin/env bash
# Run the pipeline scripts in order (see README.md). Logs go to .logs/<stage>.log.
#   bash run_all.sh            # stages 01-10; 01 and 09b are skipped when their outputs exist
#   bash run_all.sh --rebuild  # also rebuild 01 (reads the shared drive), the combined atlas in 02, and 09b (8.5 min)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
mkdir -p .logs
rebuild=false; [ "${1:-}" = "--rebuild" ] && rebuild=true
$rebuild && export REBUILD=TRUE
# Data root (box or local) comes from config.R, so the switch lives in one place (DATA_LOCATION overrides it)
data_dir="$(Rscript -e 'suppressMessages(source(here::here("config.R"))); cat(dir_data)')" || { echo "config.R failed: check DATA_LOCATION / Box Drive"; exit 1; }
echo "Data root: $data_dir"

run_r() {
  echo "=== $1"; start=$(date +%s)
  Rscript "scripts/$1.R" > ".logs/$1.log" 2>&1 || { echo "FAILED: $1 (see .logs/$1.log)"; tail -15 ".logs/$1.log"; exit 1; }
  echo "    ok ($(( $(date +%s) - start )) s)"
}

if $rebuild || [ -z "$(ls "$data_dir"/intermediate/pseudobulk/*_pb.rds 2>/dev/null)" ]; then
  run_r 01_pseudobulk
else
  echo "=== 01_pseudobulk: outputs exist, skipped"
fi

for stage in 02_harmonize_normalize 03_tau 04_marker_scores 05_gea_calibrate 06_celltype_weights \
             07_gene_lead_snps 08_stage_a_enrichment 08b_celltype_direction 09a_lead_rows; do
  run_r "$stage"
done

if $rebuild || [ ! -f "$data_dir/intermediate/deltas/lead_rows_plot_freq_hapfire.csv" ]; then
  echo "=== 09b_extract_lead_rows (about 8.5 min)"
  bash scripts/09b_extract_lead_rows.sh > .logs/09b_extract_lead_rows.log 2>&1
else
  echo "=== 09b_extract_lead_rows: output exists, skipped (rerun if lead SNPs changed)"
fi

run_r 09c_attach_snp_ids
run_r 10_stage_b_scores
run_r 10b_wdp_controls
run_r 10c_xylem_check
echo "Done. Knit the Rmds in analysis/ to see the results."
