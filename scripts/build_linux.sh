#!/usr/bin/env bash
set -euo pipefail

if (( $# != 2 )) || [[ "$1" == --help || "$1" == -h ]]; then
    printf '%s\n' 'Usage: bash scripts/build_linux.sh PYTHON_WITH_BUILD_DEPENDENCIES NEW_OUTPUT_DIRECTORY'
    exit 0
fi
[[ "$(uname -s)" == Linux ]] || { printf '%s\n' 'Build on the target Linux architecture.' >&2; exit 1; }
root=$(cd -- "$(dirname -- "$0")/.." && pwd -P)
python=$(command -v -- "$1")
version=$(<"$root/VERSION")
[[ "$("$python" -B "$root/AWBF.py" --version)" == "AWBF $version" ]]
"$python" -B -c 'import numpy, matplotlib, PyInstaller; assert PyInstaller.__version__ == "6.17.0"'
mkdir -- "$2"
output=$(cd -- "$2" && pwd -P)
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export MPLCONFIGDIR="$output/mpl"
cd "$output"
{
    uname -s -m
    getconf GNU_LIBC_VERSION
    "$python" -B -c 'import sys, numpy, matplotlib, PyInstaller; print(sys.version); print(numpy.__version__, matplotlib.__version__, PyInstaller.__version__)'
} > build-environment.txt
"$python" -B -m PyInstaller --onefile --noupx --name awbf.x \
    --hidden-import matplotlib.backends.backend_agg \
    --hidden-import matplotlib.backends.backend_pdf \
    --workpath "$output/work" --specpath "$output" --distpath "$output/bin" \
    "$root/AWBF.py" 2>&1 | tee "$output/build.log"
[[ "$("$output/bin/awbf.x" --version)" == "AWBF $version" ]]
file "$output/bin/awbf.x" > "$output/file.txt"
ldd "$output/bin/awbf.x" > "$output/ldd.txt"
if grep -q 'not found' "$output/ldd.txt"; then exit 1; fi
(cd "$output/bin" && sha256sum awbf.x > awbf.x.sha256)
printf 'Built %s\n' "$output/bin/awbf.x"

