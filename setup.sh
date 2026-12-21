#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: bash setup.sh [OPTIONS]
  --prefix DIR             Install below DIR (default: ~/.local)
  --source                 Use the included Python source
  --binary FILE            Use an existing awbf.x for this release
  --python EXE             Python 3.8+ interpreter for source mode
  --use-existing-python    Reuse an environment with NumPy and Matplotlib
  --wheelhouse DIR         Use only the local wheels in DIR for a new venv
  -h, --help               Show installation help

A release that includes bin/awbf.x defaults to binary mode.
The installer leaves your shell profile and calculation files untouched.
EOF
}

die() { printf '%s\n' "$*" >&2; exit 1; }
exists() { [[ -e "$1" || -L "$1" ]]; }
absolute_file() {
    local dir
    dir=$(cd -- "$(dirname -- "$1")" && pwd -P)
    printf '%s/%s\n' "$dir" "$(basename -- "$1")"
}

release=$(cd -- "$(dirname -- "$0")" && pwd -P)
version=$(<"$release/VERSION")
[[ "$version" =~ ^[0-9][0-9A-Za-z.-]+$ && "$version" != *..* ]] || die "Invalid release version"
prefix="$HOME/.local"
python=python3
binary=
wheelhouse=
mode=auto
existing=false
while (( $# )); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --source) mode=source; shift ;;
        --use-existing-python) existing=true; shift ;;
        --prefix|--binary|--python|--wheelhouse)
            (( $# >= 2 )) || die "$1 requires a value"
            case "$1" in
                --prefix) prefix=$2 ;;
                --binary) mode=binary; binary=$2 ;;
                --python) python=$2 ;;
                --wheelhouse) wheelhouse=$2 ;;
            esac
            shift 2 ;;
        *) die "Unknown option: $1" ;;
    esac
done
if [[ "$mode" == auto ]]; then
    mode=source
    if [[ -f "$release/bin/awbf.x" ]]; then
        mode=binary
        binary="$release/bin/awbf.x"
    fi
fi
if [[ "$mode" == binary ]]; then
    [[ -f "$binary" && -x "$binary" ]] || die "Provide an executable awbf.x for this Linux system"
    binary=$(absolute_file "$binary")
    [[ "$(head -c 4 -- "$binary")" == $'\x7fELF' ]] || die "awbf.x must be a Linux ELF executable"
    [[ "$("$binary" --version)" == "AWBF $version" ]] || die "Binary version differs from VERSION"
else
    [[ -f "$release/AWBF.py" && -d "$release/src" ]] || die "Python source is missing from this release"
    python=$(command -v -- "$python") || die "Python was not found"
    python=$(absolute_file "$python")
    "$python" -B -c 'import sys; sys.exit(0 if sys.version_info >= (3, 8) else 1)' ||
        die "AWBF source mode requires Python 3.8 or newer"
    if [[ -n "$wheelhouse" ]]; then
        "$existing" && die "Choose either --wheelhouse or --use-existing-python"
        wheelhouse=$(cd -- "$wheelhouse" && pwd -P)
    fi
fi

[[ -n "$prefix" ]] || die "Installation prefix cannot be empty"
mkdir -p -- "$prefix"
prefix=$(cd -- "$prefix" && pwd -P)
lib="$prefix/lib/awbf"
bin="$prefix/bin"
destination="$lib/$version"
mkdir -p -- "$lib" "$bin"
[[ "$(cd -- "$lib" && pwd -P)" == "$lib" && "$(cd -- "$bin" && pwd -P)" == "$bin" ]] ||
    die "Use a prefix with bin and lib/awbf directories within it"
for path in "$destination" "$bin/awbf" "$bin/awbf.x"; do
    if exists "$path"; then
        die "Installation path already exists: $path. Choose another prefix."
    fi
done
mkdir -- "$destination"
tmp_launcher=
binary_link=false
finished=false
cleanup() {
    if [[ -n "$tmp_launcher" ]]; then rm -f -- "$tmp_launcher"; fi
    if ! "$finished"; then
        if "$binary_link"; then rm -f -- "$bin/awbf.x"; fi
        if [[ "$destination" == "$lib/$version" && -d "$destination" && ! -L "$destination" ]]; then
            rm -rf -- "$destination"
        fi
    fi
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

if [[ "$mode" == binary ]]; then
    install -m 755 -- "$binary" "$destination/awbf.x"
    ln -s -- "../lib/awbf/$version/awbf.x" "$bin/awbf.x"
    binary_link=true
else
    cp -R -- "$release/AWBF.py" "$release/src" "$destination/"
    runtime=$python
    if ! "$existing"; then
        "$python" -B -m venv "$destination/venv"
        runtime="$destination/venv/bin/python"
        pip_options=(--only-binary=:all:)
        if [[ -n "$wheelhouse" ]]; then pip_options+=(--no-index --find-links "$wheelhouse"); fi
        "$runtime" -B -m pip install "${pip_options[@]}" --no-compile -r "$release/requirements.txt"
    fi
    "$runtime" -B -c 'import numpy, matplotlib' || die "NumPy and Matplotlib are required"
    [[ "$("$runtime" -B "$destination/AWBF.py" --version)" == "AWBF $version" ]] ||
        die "Source version differs from VERSION"
    printf '%s\n' "$runtime" > "$destination/python-path"
fi

tmp_launcher=$(mktemp "$bin/.awbf-launcher.XXXXXXXX")
{
    printf '#!/usr/bin/env bash\nset -euo pipefail\nversion=%q\n' "$version"
    cat <<'EOF'
bindir=$(cd -- "$(dirname -- "$0")" && pwd -P)
release="$bindir/../lib/awbf/$version"
runner=("$release/awbf.x")
if [[ -f "$release/python-path" ]]; then
    runner=("$(<"$release/python-path")" -B "$release/AWBF.py")
fi
export MPLBACKEND="${MPLBACKEND:-Agg}"
for arg in "$@"; do
    case "$arg" in
        --workdir|--workdir=*|--input|--input=*|-in|-in=*) exec "${runner[@]}" "$@" ;;
    esac
done
exec "${runner[@]}" --workdir "$PWD" "$@"
EOF
} > "$tmp_launcher"
chmod 755 -- "$tmp_launcher"
ln -- "$tmp_launcher" "$bin/awbf"
finished=true
printf 'Installed AWBF %s in %s (%s)\n' "$version" "$prefix" "$mode"
printf 'export PATH=%q:$PATH\n' "$bin"
printf 'In a calculation directory, run awbf --task init\n'

