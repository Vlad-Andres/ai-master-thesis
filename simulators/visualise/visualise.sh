#!/usr/bin/env bash
# Run a short simulation with -visualise and open the trajectory in the browser.
#
#   visualise/visualise.sh SIM STRUCTURE [extra simulator flags...]
#
# Every Monte Carlo step becomes a frame, so STEPS and ROUNDS default to small
# values (50 and 2). The other environment variables are the same as for run.sh.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
[ $# -ge 2 ] || { sed -n '2,7p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }

result="$(STEPS="${STEPS:-50}" ROUNDS="${ROUNDS:-2}" "$here/../run.sh" "$@" -visualise)"
out="$(dirname "$result")"

# The trajectory, plus the per-round stats and the run summary when they exist.
files=("$out/lattice-trajectory-N0.tsv")
for f in "$out/statsTable0.txt" "$out/result.json"; do
  [ -f "$f" ] && files+=("$f")
done
PAGE="$out/lattice-viewer.html" "$here/open-viewer.sh" "${files[@]}"
