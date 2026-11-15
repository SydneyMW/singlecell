#!/usr/bin/env bash
# =============================================================================
# 09b_extract_lead_rows.sh -- one streaming pass over the hapFIRE plot-frequency file (13 GB, about 8.5 min)
# In:  data/external/hapfire/PHASE_1_2_COMBINED_hapFIRE_allele_frequency.csv.gz
#      data/intermediate/deltas/lead_rows_hapfire.txt, plot_samples.txt (09a)
# Out: data/intermediate/deltas/lead_rows_plot_freq_hapfire.csv   row + one column per plot
#
# The file's rows have no SNP IDs: row k of it is row k of the p0 file. Keeps only the requested row numbers and
# only the columns for the analysed plots. The printed "Data rows in file" must equal the p0 row count (3,235,480).
#
# Usage (from anywhere):  bash scripts/09b_extract_lead_rows.sh            # project defaults (data root from config.R)
#                         bash scripts/09b_extract_lead_rows.sh FREQ_FILE LEAD_ROWS.txt PLOT_SAMPLES.txt OUT.csv
#   FREQ_FILE        comma-separated; header = plot names (e.g. 1_1_1); plain text, .gz or .zst
#   LEAD_ROWS.txt    one row number per line (1 = first data row, i.e. the first row after the header)
#   PLOT_SAMPLES.txt one plot name per line, e.g. 1_3_2 (a leading X or quotes in the header are ignored)
#   OUT.csv          result: row plus one column per plot found
# Next: Rscript scripts/09c_attach_snp_ids.R
# =============================================================================
set -euo pipefail
project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [ $# -eq 0 ]; then
  # data root (box or local) from config.R, honouring DATA_LOCATION
  data_dir="$(cd "$project_root" && Rscript -e 'suppressMessages(source(here::here("config.R"))); cat(dir_data)')"
  set -- "$data_dir/external/hapfire/PHASE_1_2_COMBINED_hapFIRE_allele_frequency.csv.gz" \
         "$data_dir/intermediate/deltas/lead_rows_hapfire.txt" \
         "$data_dir/intermediate/deltas/plot_samples.txt" \
         "$data_dir/intermediate/deltas/lead_rows_plot_freq_hapfire.csv"
fi
[ $# -eq 4 ] || { echo "Usage: $0 [FREQ_FILE LEAD_ROWS.txt PLOT_SAMPLES.txt OUT.csv]" >&2; exit 1; }
for f in "$1" "$2" "$3"; do [ -f "$f" ] || { echo "Missing input: $f (run scripts/09a_lead_rows.R first?)" >&2; exit 1; }; done
tray=$1; rowfile=$2; plots=$3; out=$4

case "$tray" in
  *.gz)  if command -v pigz >/dev/null; then reader="pigz -dc"; else reader="gzip -dc"; fi ;;
  *.zst) reader="zstd -dc" ;;
  *)     reader="cat" ;;
esac

export LC_ALL=C
$reader "$tray" | awk -F',' -v OFS=',' -v rowfile="$rowfile" -v plotfile="$plots" '
BEGIN {
  while ((getline line < rowfile) > 0) { if (line != "") { rows[line + 0] = 1; nrows++ } }
  while ((getline line < plotfile) > 0) { if (line != "") { want[line] = 1; nwant++ } }
}
NR == 1 {
  for (i = 1; i <= NF; i++) {
    name = $i; gsub(/"/, "", name); gsub(/\r/, "", name); sub(/^X/, "", name)
    if (name in want) { keep[++n] = i; label[n] = name }
  }
  if (n == 0) { print "No requested plot found in the header" > "/dev/stderr"; exit 1 }
  if (n < nwant) printf "Warning: %d of %d requested plots are not in the header\n", nwant - n, nwant > "/dev/stderr"
  printf "row"; for (k = 1; k <= n; k++) printf ",%s", label[k]; printf "\n"
  next
}
# the row test comes first so the 38 GB of unwanted lines are never split into fields
((NR - 1) in rows) {
  printf "%d", NR - 1
  for (k = 1; k <= n; k++) { v = $(keep[k]); sub(/\r$/, "", v); printf ",%s", v }
  printf "\n"; kept++
}
END {
  printf "Data rows in file: %d\nRequested rows: %d, kept: %d, plot columns: %d\n", NR - 1, nrows, kept, n > "/dev/stderr"
  if (kept < nrows) print "Warning: some requested row numbers are beyond the end of the file; the file and the seed file do not line up" > "/dev/stderr"
}
' > "$out.tmp"
mv "$out.tmp" "$out"
