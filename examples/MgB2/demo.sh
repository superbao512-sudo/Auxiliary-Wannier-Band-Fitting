#!/usr/bin/env bash
set -euo pipefail

if (( $# == 0 )) || [[ "$1" == --help || "$1" == -h ]]; then
    printf '%s\n' 'Usage: bash demo.sh NEW_WORK_DIRECTORY [AWBF command and arguments]'
    printf '%s\n' 'Example: bash demo.sh "$PWD/MgB2-demo" awbf'
    exit 0
fi
example=$(cd -- "$(dirname -- "$0")" && pwd -P)
work=$1
shift
if (( $# == 0 )); then
    if command -v awbf >/dev/null 2>&1; then
        set -- awbf
    else
        set -- python3 -B "$example/../../AWBF.py"
    fi
fi
mkdir -- "$work"
work=$(cd -- "$work" && pwd -P)
cp -R -- "$example/inputs-file" "$example/first_calculation" "$work/"
cp -- "$example/input.dat" "$example/scope.json" "$work/"
export MPLBACKEND="${MPLBACKEND:-Agg}"
"$@" --workdir "$work" --backend QE --task check --for-task all
"$@" --workdir "$work" --backend QE --task all
"$@" --workdir "$work" --backend QE --task fit_quality
"$@" --workdir "$work" --backend QE --task scan --scan-action scope \
    --scan-spec "$work/scope.json" --scan-dir "$work/scope"
printf 'AWBF reports and figures: %s\n' "$work/outputs-file/QE"
printf 'Full-grid scan proposal: %s\n' "$work/scope/scope.json"

