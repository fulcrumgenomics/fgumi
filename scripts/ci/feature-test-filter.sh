#!/usr/bin/env bash
# Print a nextest filterset selecting the fgumi tests in every module whose
# source file names a cargo feature, and in its submodules. It is derived from
# the source, so a test newly gated on the feature is selected without editing
# CI. Effects a feature has through its dependencies, such as replacing the
# allocator, are not detected.
#
# Usage: scripts/ci/feature-test-filter.sh <feature>
set -euo pipefail

[ "$#" -eq 1 ] || { echo "usage: $0 <feature>" >&2; exit 2; }
cd "$(dirname "$0")/../.."

files="$(grep -rlF --include='*.rs' "feature = \"$1\"" src tests | LC_ALL=C sort)" || {
  echo "no source file names the feature '$1'" >&2
  exit 1
}

filter=""
while read -r file; do
  path="${file%.rs}"
  case "$path" in
    # Modules shared by test binaries: run everything that may use them.
    tests/integration/helpers/* | tests/integration/helpers) filter="${filter:+$filter | }kind(test)"; continue ;;
    src/lib/* | tests/integration/*) path="${path%/mod}" ;;
  esac
  case "$path" in
    src/lib/lib | src/lib) term='binary_id(fgumi)' ;;
    src/lib/*) module="${path#src/lib/}"; term="(binary_id(fgumi) & test(/^${module//\//::}::/))" ;;
    src/main) term='binary_id(fgumi::bin/fgumi)' ;;
    tests/*/main) path="${path#tests/}"; term="binary_id(fgumi::${path%/main})" ;;
    # `tests/integration` is one binary; another directory holds shared modules.
    tests/integration/*) module="${path#tests/integration/}"; term="(binary_id(fgumi::integration) & test(/^${module//\//::}::/))" ;;
    tests/*/*) term='kind(test)' ;;
    tests/*) term="binary_id(fgumi::${path#tests/})" ;;
    *) echo "cannot map '$file' to a test module" >&2; exit 1 ;;
  esac
  filter="${filter:+$filter | }$term"
done <<< "$files"
printf '%s\n' "$filter"
