#!/usr/bin/env bash
set -eu
root=$(cd "$(dirname "$0")" && pwd)
for elements in 100 500; do
    "$root/run_case.sh" "$root/cases/viscous1d.cfg" "elements=$elements" "$@"
done
