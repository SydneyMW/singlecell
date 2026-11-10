#!/usr/bin/env bash
# One streaming pass over the big tray CSV, whose rows have no SNP IDs: row k of the file is row k of the seed file.
# Keeps only the requested row numbers and only the columns for the plots you analyse.
#
# Usage: extract_lead_rows.sh TRAY_FILE LEAD_ROWS.txt PLOT_SAMPLES.txt OUT.csv
#   TRAY_FILE        comma-separated; header = plot names (e.g. 1_1_1); one data row per seed-file row
#                    (plain text, .gz or .zst)
#   LEAD_ROWS.txt    one row number per line (1 = first data row, i.e. the first row after the header)
#   PLOT_SAMPLES.txt one plot name per line, e.g. 1_3_2 (a leading X or quotes in the header are ignored)
#   OUT.csv          result: row plus one column per plot found
set -euo pipefail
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
