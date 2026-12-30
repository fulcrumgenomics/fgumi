#!/usr/bin/env bash
# Exercise start-server.sh against a stub sccache: a server that starts must
# turn the wrapper on, and one that does not must leave it off without failing.
# Only a merge queue run's server is read-only.
set -euo pipefail

script="$(dirname "$0")/start-server.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/bin"
# pkill stub: never touch real processes.
printf '#!/bin/sh\nexit 0\n' > "$tmp/bin/pkill"
chmod +x "$tmp/bin/pkill"

check() { # <event> <stub exit code> <expected GITHUB_ENV> <expected cache mode>
  # shellcheck disable=SC2016 # the stub expands it
  printf '#!/bin/sh\necho "${SCCACHE_GHA_RW_MODE:-default}" > "%s"\nexit %s\n' "$tmp/mode" "$2" > "$tmp/sccache"
  chmod +x "$tmp/sccache"
  : > "$tmp/env"
  env -u SCCACHE_GHA_RW_MODE GITHUB_EVENT_NAME="$1" PATH="$tmp/bin:$PATH" SCCACHE_PATH="$tmp/sccache" GITHUB_ENV="$tmp/env" bash "$script" > /dev/null
  if [[ "$(cat "$tmp/env")" != "$3" ]]; then
    echo "$1, server exit $2: expected GITHUB_ENV [$3], got [$(cat "$tmp/env")]" >&2
    exit 1
  fi
  if [[ "$(cat "$tmp/mode")" != "$4" ]]; then
    echo "$1, server exit $2: expected cache mode [$4], got [$(cat "$tmp/mode")]" >&2
    exit 1
  fi
}

started=$'SCCACHE_GHA_ENABLED=true\nRUSTC_WRAPPER=sccache'
read_only='SCCACHE_GHA_RW_MODE=READ_ONLY'
for event in pull_request push schedule workflow_dispatch; do
  check "$event" 0 "$started" default
done
check merge_group 0 "$read_only"$'\n'"$started" READ_ONLY
check pull_request 2 'RUSTC_WRAPPER=' default
check merge_group 2 "$read_only"$'\nRUSTC_WRAPPER=' READ_ONLY
echo "start-server.sh: every outcome behaves"
