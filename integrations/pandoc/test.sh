#!/usr/bin/env bash
# Integration test for the Pandoc Lua filter. Skips when pandoc or the
# asciichem CLI is unavailable.
set -euo pipefail

command -v pandoc >/dev/null 2>&1 || { echo "skip: pandoc not installed"; exit 0; }
bin=${ASCIICHEM_BIN:-asciichem}
command -v "$bin" >/dev/null 2>&1 || { echo "skip: asciichem CLI not available"; exit 0; }
export ASCIICHEM_BIN="$bin"

dir=$(cd "$(dirname "$0")" && pwd)

html=$(pandoc "$dir/example.md" --lua-filter="$dir/asciichem.lua" -t html)
echo "$html" | grep -q '<svg' || { echo "FAIL: html output has no <svg>"; exit 1; }
if echo "$html" | grep -q '<code class="asciichem">'; then
  echo "FAIL: an asciichem block was left unrendered"; exit 1
fi

latex=$(pandoc "$dir/example.md" --lua-filter="$dir/asciichem.lua" -t latex)
echo "$latex" | grep -q '\\ce{' || { echo "FAIL: latex output has no \\ce{...}"; exit 1; }

bad=$(printf '```asciichem\nCa(OH_2\n```\n' | pandoc --lua-filter="$dir/asciichem.lua" -t html 2>/dev/null)
echo "$bad" | grep -q 'Ca(OH_2' || { echo "FAIL: malformed block lost its source"; exit 1; }

echo "ok"
