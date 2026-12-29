#!/usr/bin/env bash
# Download a URL to a file safely.
#   fetch.sh <url> <output> [expected size in bytes, or NA]
# Writes to <output>.part first and renames on success, so an interrupted
# download never looks finished. Retries transient errors, resumes partial files.
set -euo pipefail
url="$1" out="$2" expected="${3:-NA}"
mkdir -p "$(dirname "$out")"

echo "[fetch] $url -> $out"
curl --fail --location --silent --show-error \
     --retry 5 --retry-delay 15 --retry-all-errors \
     --continue-at - --output "$out.part" "$url"
size="$(stat -c %s "$out.part")"
if [[ "$expected" != NA && "$size" != "$expected" ]]; then
    echo "ERROR: $url: got $size bytes, expected $expected" >&2
    rm -f "$out.part"
    exit 1
fi
mv "$out.part" "$out"
echo "[fetch] done: $size bytes"
