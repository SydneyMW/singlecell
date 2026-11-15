#!/usr/bin/env bash
# =============================================================================
# sync_data.sh -- copy data between the local folder (./data) and Box ($PROJECT_DATA_BOX/<repo>)
#
#   bash sync_data.sh push            # local -> Box   (after working with DATA_LOCATION=local)
#   bash sync_data.sh pull            # Box   -> local (before working with DATA_LOCATION=local)
#   bash sync_data.sh push --dry-run  # only list what would be copied
#   options:  --archive   also sync archive/data and archive/workspace
#             --yes       don't ask for confirmation (for non-interactive use)
#
# Safe by design: it never deletes anything, and it never overwrites a file that is newer at the destination
# (rsync --update). It always shows the list of files first and asks before copying.
# Both paths come from config.R (data_roots), so they match what the scripts use.
# =============================================================================
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

usage() { sed -n '4,10p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
direction="${1:-}"; [ "$direction" = push ] || [ "$direction" = pull ] || usage; shift
dry_run=false; archive=false; assume_yes=false
for arg in "$@"; do
  case "$arg" in
    --dry-run) dry_run=true ;;
    --archive) archive=true ;;
    --yes)     assume_yes=true ;;
    *) usage ;;
  esac
done

roots="$(Rscript -e 'suppressMessages(source(here::here("config.R"))); cat(data_roots$local, data_roots$box, sep = "\n")')" \
  || { echo "config.R failed: is Box Drive running and PROJECT_DATA_BOX set in ~/.Renviron?" >&2; exit 1; }
local_root="$(sed -n 1p <<< "$roots")"; box_root="$(sed -n 2p <<< "$roots")"
[ -d "$box_root" ] || { echo "Box folder not found: $box_root (is Box Drive running?)" >&2; exit 1; }

# pairs of "local:box" folders to sync
pairs=("$local_root/|$box_root/")
$archive && pairs+=("$PWD/archive/data/|$box_root/archive/data/" "$PWD/archive/workspace/|$box_root/archive/workspace/")

rsync_opts=(-a --update --human-readable --exclude .DS_Store --exclude archive/)   # archive/ only via --archive
run_rsync() {   # $1 = source, $2 = destination, rest = extra options
  local src="$1" dst="$2"; shift 2
  [ -d "$src" ] || { echo "  (skipped: $src does not exist)"; return 0; }
  mkdir -p "$dst"
  rsync "${rsync_opts[@]}" "$@" "$src" "$dst"
}

echo "Direction: $direction ($([ "$direction" = push ] && echo "local -> Box" || echo "Box -> local"))"
total=0
for pair in "${pairs[@]}"; do
  l="${pair%%|*}"; b="${pair##*|}"
  if [ "$direction" = push ]; then src="$l"; dst="$b"; else src="$b"; dst="$l"; fi
  echo "--- $src -> $dst"
  changes="$(run_rsync "$src" "$dst" --dry-run --itemize-changes | grep -E '^>f' || true)"
  if [ -z "$changes" ]; then echo "  up to date"; continue; fi
  n=$(wc -l <<< "$changes" | tr -d ' '); total=$((total + n))
  sed 's/^[^ ]* /  /' <<< "$changes" | head -40
  [ "$n" -gt 40 ] && echo "  ... and $((n - 40)) more"
done

[ "$total" -eq 0 ] && { echo "Nothing to copy."; exit 0; }
$dry_run && { echo "Dry run: $total file(s) would be copied. Nothing changed."; exit 0; }
if ! $assume_yes; then
  [ -t 0 ] || { echo "Not interactive: rerun with --yes to copy $total file(s)." >&2; exit 1; }
  read -r -p "Copy $total file(s)? [y/N] " answer
  [[ "$answer" =~ ^[Yy]$ ]] || { echo "Cancelled. Nothing changed."; exit 0; }
fi

for pair in "${pairs[@]}"; do
  l="${pair%%|*}"; b="${pair##*|}"
  if [ "$direction" = push ]; then src="$l"; dst="$b"; else src="$b"; dst="$l"; fi
  run_rsync "$src" "$dst" --stats | grep -E 'Number of regular files transferred|Total transferred file size' | sed 's/^/  /'
done
echo "Done. Box Drive uploads in the background: check its menu bar icon before going offline."
