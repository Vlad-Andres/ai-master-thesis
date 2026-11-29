#!/usr/bin/env bash
# Open files from a run in the lattice viewer.
#
#   visualise/open-viewer.sh FILE...
#
# Give it a trajectory (lattice-trajectory-N0.tsv) or a structure (.pdb), plus any of
# statsTable0.txt, design.out and result.json. Each file goes into a copy of
# lattice-viewer.html unchanged; the page reads it according to its file name.
# The page is written to a temporary folder, or to $PAGE if set.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
[ $# -ge 1 ] || { sed -n '2,9p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
for f in "$@"; do [ -r "$f" ] || { echo "cannot read $f" >&2; exit 1; }; done

page="${PAGE:-$(mktemp -d)/lattice-viewer.html}"
files="$(mktemp)"
for f in "$@"; do
  printf '<pre hidden data-name="%s">' "$(basename "$f")"
  sed 's/&/\&amp;/g; s/</\&lt;/g' "$f"     # so the file's text can't be read as HTML
  echo '</pre>'
done > "$files"
sed "/<!-- files:/r $files" "$here/lattice-viewer.html" > "$page"
rm "$files"

echo "$page"
if command -v open > /dev/null; then
  open "$page"
elif command -v xdg-open > /dev/null; then
  xdg-open "$page"
fi
