#!/bin/sh
set -eu
here=$(dirname "$0")
if [ ! -x "$here/folioclade" ]; then "$here/build.sh"; fi
exec "$here/folioclade" "$@"
