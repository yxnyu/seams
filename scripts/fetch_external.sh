#!/usr/bin/env bash
# Download the four public files that the labels and the baseline comparison need, at a pinned commit, and verify them.
#
#   source : https://github.com/LDeng0205/StaB-ddG  (MIT License), commit b19a5d72637a6b581b16f38af39383658e5ae1a5
#   files  : baselines/flexddg.csv, baselines/foldx.csv, baselines/StaB-ddG.csv, data/SKEMPI/skempi_v2.csv  (about 2.3 MB in total)
#   target : external/<name>/<file>   (git-ignored; each file in its own folder)
#
# The files are only ever read as data by the scripts; nothing downloaded is executed.
set -euo pipefail

COMMIT=b19a5d72637a6b581b16f38af39383658e5ae1a5
BASE="https://raw.githubusercontent.com/LDeng0205/StaB-ddG/${COMMIT}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EXT="${ROOT}/external"

# remote path | local path under external/ | sha256
FILES=(
  "baselines/flexddg.csv|flexddg/flexddg.csv|f59304a991accdcce80bdcdf415f121a7647ec580cbc4460ccebc7729ab250bc"
  "baselines/foldx.csv|foldx/foldx.csv|b8dc52e71eccb13bc0e8a0abe60cb9d6bae7398cfa6cfccfa94d02e1a825f2ef"
  "baselines/StaB-ddG.csv|stabddg/StaB-ddG.csv|56c95f2b0a7469ab026f46adabe6c304a240790e1b876731eeb2c92ef822bf3c"
  "data/SKEMPI/skempi_v2.csv|skempi/skempi_v2.csv|76f8e60d09eaa4f05fb265063886859a86895c0b2fb225e31fe82928a883972d"
)

sha256_of() {
  if command -v shasum >/dev/null 2>&1; then shasum -a 256 "$1" | cut -d' ' -f1; else sha256sum "$1" | cut -d' ' -f1; fi
}

status=0
for spec in "${FILES[@]}"; do
  IFS='|' read -r remote local want <<< "${spec}"
  dest="${EXT}/${local}"
  mkdir -p "$(dirname "${dest}")"
  if [[ -f "${dest}" && "$(sha256_of "${dest}")" == "${want}" ]]; then
    echo "ok (already present)  ${local}"
    continue
  fi
  curl -fsSL --retry 3 --max-time 180 -o "${dest}" "${BASE}/${remote}"
  got="$(sha256_of "${dest}")"
  if [[ "${got}" == "${want}" ]]; then
    echo "ok  ${local}"
  else
    echo "CHECKSUM MISMATCH  ${local}: got ${got}, expected ${want}" >&2
    status=1
  fi
done
echo "${COMMIT}" > "${EXT}/COMMIT.txt"
exit "${status}"
