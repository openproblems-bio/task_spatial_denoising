#!/bin/bash

set -e

# on macOS the temporary directory is behind a symlink (/var -> /private/var), which makes lamindb
# refuse the throwaway cache of common's sync ("resolves outside the cache directory")
if [ "$(uname)" = Darwin ]; then
  export TMPDIR="$(cd "${TMPDIR:-/tmp}" && pwd -P)"
fi

common/scripts/sync_resources
