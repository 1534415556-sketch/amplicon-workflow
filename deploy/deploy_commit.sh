#!/usr/bin/env bash
# Fetch an exact revision into a new directory. Never starts an analysis.
set -euo pipefail
if [[ $# != 3 || ! $2 =~ ^[0-9a-fA-F]{40}$ ]]; then
  echo 'Usage: bash deploy/deploy_commit.sh REPOSITORY_URL FULL_COMMIT NEW_DIRECTORY' >&2
  exit 2
fi
repository=$1
revision=$2
destination=$3
if [[ -e "$destination" || -L "$destination" ]]; then
  echo "Refusing existing deployment path: $destination" >&2
  exit 2
fi
mkdir -p -- "$(dirname -- "$destination")"
mkdir -- "$destination"
git -C "$destination" init --quiet
git -C "$destination" remote add origin "$repository"
git -C "$destination" fetch --depth 1 origin "$revision"
git -C "$destination" checkout --detach FETCH_HEAD
actual=$(git -C "$destination" rev-parse HEAD)
if [[ "$actual" != "$revision" ]]; then
  echo 'Fetched revision does not match the requested commit' >&2
  exit 1
fi
printf 'Deployed commit %s to %s\nNo analysis was started.\n' "$actual" "$destination"
