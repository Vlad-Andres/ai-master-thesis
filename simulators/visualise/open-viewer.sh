#!/usr/bin/env bash
# Open files from a run in the lattice viewer.
#
#   visualise/open-viewer.sh [--compact] FILE...
#
# Give it a trajectory (lattice-trajectory-N0.tsv) or a structure (.pdb), plus any of
# statsTable0.txt, design.out and result.json. Each file goes into a copy of
# lattice-viewer.html unchanged; the page reads it according to its file name.
# --compact shows only the 3D view, with the hover readout on top of it.
# The page is written to a temporary folder, or to $PAGE if set.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
compact=0
if [ "${1-}" = --compact ]; then compact=1; shift; fi
[ $# -ge 1 ] || { sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
for f in "$@"; do [ -r "$f" ] || { echo "cannot read $f" >&2; exit 1; }; done

page="${PAGE:-$(mktemp -d)/lattice-viewer.html}"
files="$(mktemp)"
for f in "$@"; do
  printf '<pre hidden data-name="%s">' "$(basename "$f")"
  sed 's/&/\&amp;/g; s/</\&lt;/g' "$f"     # so the file's text can't be read as HTML
  echo '</pre>'
done > "$files"

# One self-contained page: the CSS and JS written in place of the tags that load them,
# and the files before the script that reads them
awk -v here="$here" -v files="$files" -v compact="$compact" '
  function copy(path,    line) { while ((getline line < path) > 0) print line; close(path) }
  compact && /^<html / { sub(/>$/, " class=\"compact\">") }
  /^<link rel="stylesheet" href="lattice-viewer.css">$/ { print "<style>"; copy(here "/lattice-viewer.css"); print "</style>"; next }
  /^<script src="lattice-viewer.js"><\/script>$/ { print "<script>"; copy(here "/lattice-viewer.js"); print "</script>"; next }
  { print }
  /<!-- files:/ { copy(files) }
' "$here/lattice-viewer.html" > "$page"
rm "$files"

echo "$page"
if command -v open > /dev/null; then
  open "$page"
elif command -v xdg-open > /dev/null; then
  xdg-open "$page"
fi
