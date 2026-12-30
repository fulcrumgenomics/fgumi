#!/usr/bin/env bash
# Exercise start-server.sh against a stub sccache: a server that starts must
# turn the wrapper on, and one that does not must leave it off without failing.
# The server must get the storage that later steps are told about, and only a
# merge queue run's use of the GitHub Actions cache is read-only.
set -euo pipefail

script="$(dirname "$0")/start-server.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/bin"
# pkill stub: never touch real processes.
printf '#!/bin/sh\nexit 0\n' > "$tmp/bin/pkill"
chmod +x "$tmp/bin/pkill"

check() { # <event> <stub exit code> <archive dir> <expected GITHUB_ENV> <expected server settings>
  # shellcheck disable=SC2016 # the stub expands these
  printf '#!/bin/sh\necho "gha=$SCCACHE_GHA_ENABLED mode=$SCCACHE_GHA_RW_MODE dir=$SCCACHE_DIR size=$SCCACHE_CACHE_SIZE idle=$SCCACHE_IDLE_TIMEOUT" > "%s"\nexit %s\n' \
    "$tmp/settings" "$2" > "$tmp/sccache"
  chmod +x "$tmp/sccache"
  : > "$tmp/env"
  env -u SCCACHE_GHA_ENABLED -u SCCACHE_GHA_RW_MODE -u SCCACHE_DIR -u SCCACHE_CACHE_SIZE -u SCCACHE_IDLE_TIMEOUT \
    GITHUB_EVENT_NAME="$1" ARCHIVE_DIR="$3" PATH="$tmp/bin:$PATH" SCCACHE_PATH="$tmp/sccache" GITHUB_ENV="$tmp/env" \
    bash "$script" > /dev/null
  if [[ "$(cat "$tmp/env")" != "$4" ]]; then
    echo "$1, server exit $2, archive [$3]: expected GITHUB_ENV [$4], got [$(cat "$tmp/env")]" >&2
    exit 1
  fi
  if [[ "$(cat "$tmp/settings")" != "$5" ]]; then
    echo "$1, server exit $2, archive [$3]: expected settings [$5], got [$(cat "$tmp/settings")]" >&2
    exit 1
  fi
}

archive_env=$'SCCACHE_DIR=/archive\nSCCACHE_CACHE_SIZE=1G\nRUSTC_WRAPPER=sccache'
archive_settings='gha= mode= dir=/archive size=1G idle=0'
for event in pull_request push schedule workflow_dispatch; do
  check "$event" 0 "" $'SCCACHE_GHA_ENABLED=true\nRUSTC_WRAPPER=sccache' 'gha=true mode= dir= size= idle=0'
  check "$event" 0 /archive "$archive_env" "$archive_settings"
done
check merge_group 0 "" $'SCCACHE_GHA_ENABLED=true\nSCCACHE_GHA_RW_MODE=READ_ONLY\nRUSTC_WRAPPER=sccache' \
  'gha=true mode=READ_ONLY dir= size= idle=0'
check merge_group 0 /archive "$archive_env" "$archive_settings"
check pull_request 2 "" 'RUSTC_WRAPPER=' 'gha=true mode= dir= size= idle=0'
check merge_group 2 "" 'RUSTC_WRAPPER=' 'gha=true mode=READ_ONLY dir= size= idle=0'
check pull_request 2 /archive 'RUSTC_WRAPPER=' "$archive_settings"
echo "start-server.sh: every outcome behaves"
