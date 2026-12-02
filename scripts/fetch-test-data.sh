#!/usr/bin/env bash
# Fetch mxi test data from GitHub release assets and verify checksums.
#
# Usage:
#   scripts/fetch-test-data.sh [dataset ...]     # default: all datasets
#
# Data lands in $MXI_TEST_DATA/<dataset>/ (default: <repo>/test-data/).
# Files already present with the right checksum are not downloaded again.
# Each dataset's files sit in one directory, so the external links in the
# master file resolve.
#
# To add a dataset: upload its files (plus a SHA256SUMS) to a new release
# of graeme-winter/mxi-test-data, then add a manifest entry below. Never
# replace files in an existing release; cut a new tag instead.

set -euo pipefail

REPO="graeme-winter/mxi-test-data"
DATASETS="ins10"

# Prints the release tag, then "sha256  filename" lines (pinned here, not
# fetched). Written as a case statement so it runs on macOS's bash 3.2.
manifest() {
  case "$1" in
    ins10) cat <<'EOF'
v1
8dfdcbdab81efd11ee921d5753f4bc278d548d15a855d913b7653312f59cbf13  ins10_1.nxs
2570f531734a34dbbf082559ab6056e8b43b048b8a3897dcf7fff4b33b0e18b7  ins10_1_meta.h5
84393b14fa5f5fba943a0ac9e7ea2967d036ad24d4d4a9d1be712aac7d071e48  ins10_1_000001.h5
EOF
    ;;
    *) return 1 ;;
  esac
}

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(git -C "$here" rev-parse --show-toplevel 2>/dev/null || dirname "$here")"
dest_root="${MXI_TEST_DATA:-$root/test-data}"

if command -v sha256sum >/dev/null 2>&1; then
  sha256() { sha256sum "$1" | cut -d' ' -f1; }
else
  sha256() { shasum -a 256 "$1" | cut -d' ' -f1; }   # macOS
fi

fetch_dataset() {
  local name="$1" list tag
  if ! list="$(manifest "$name")"; then
    echo "unknown dataset: $name (known: $DATASETS)" >&2
    return 1
  fi
  tag="$(head -n 1 <<< "$list")"
  local base="https://github.com/$REPO/releases/download/$tag"
  local dir="$dest_root/$name"
  mkdir -p "$dir"

  local sum file got
  while read -r sum file; do
    [[ -z "${sum:-}" ]] && continue
    if [[ -f "$dir/$file" && "$(sha256 "$dir/$file")" == "$sum" ]]; then
      echo "ok      $name/$file"
      continue
    fi
    echo "fetch   $name/$file"
    curl -fL --retry 3 --retry-delay 2 --progress-bar \
      -o "$dir/$file.part" "$base/$file"
    got="$(sha256 "$dir/$file.part")"
    if [[ "$got" != "$sum" ]]; then
      rm -f "$dir/$file.part"
      echo "checksum mismatch for $name/$file: got $got, want $sum" >&2
      return 1
    fi
    mv "$dir/$file.part" "$dir/$file"
    echo "ok      $name/$file"
  done <<< "$(tail -n +2 <<< "$list")"
}

if (( $# == 0 )); then
  set -- $DATASETS
fi
for ds in "$@"; do
  fetch_dataset "$ds"
done
echo "test data in $dest_root"
