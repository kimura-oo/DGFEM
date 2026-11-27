#!/usr/bin/env bash
set -e
root=$(cd "$(dirname "$0")" && pwd)

targets="linear_dg convecdiff_ldg burg_ldg burgers1d viscous1d"
sources() {
    case "$1" in
        linear_dg) files=("$root/linear_dg/main/dg_solver.f90") ;;
        convecdiff_ldg|burg_ldg) files=("$root/$1/main/"*.f90) ;;
        burgers1d) files=("$root/test_1d/1D_Burgers_DG/pgm/p-adap_dg-jump.f90") ;;
        viscous1d) files=("$root/test_1d/1D_viscous_burgers_DG/pgm/dg_solver_visc.f90") ;;
        test_ssprk3) files=("$root/tests/test_ssprk3.f90") ;;
        test_viscous_reference) files=("$root/tests/test_viscous_reference.f90") ;;
        *) echo "Unknown target: $1. Available: $targets" >&2; exit 2 ;;
    esac
}

if [[ ${1:-} == --list ]]; then printf '%s\n' $targets; exit 0; fi
if (( $# > 2 )); then echo "Usage: $0 [target|all] [build-directory]" >&2; exit 2; fi
target=${1:-all}
dest=${2:-"$root/build"}
mkdir -p "$dest"
dest=$(cd "$dest" && pwd)
temp=$(mktemp -d "$dest/.compile.XXXXXXXX")
trap 'rm -rf "$temp"' EXIT
cd "$temp"
fc=${FC:-gfortran}
read -r -a flags <<< "${FFLAGS:--O2 -ffree-line-length-none}"
read -r -a ldflags <<< "${LDFLAGS:-}"
sdk=()
if [[ $(uname -s) == Darwin ]]; then
    sdkroot=${SDKROOT:-/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk}
    if [[ ! -d "$sdkroot" ]]; then sdkroot=$(xcrun --sdk macosx --show-sdk-path); fi
    sdk=(-isysroot "$sdkroot")
fi
if [[ $target == all ]]; then read -r -a selected <<< "$targets"; else selected=("$target"); fi
for name in "${selected[@]}"; do
    sources "$name"
    mkdir "$name"
    compile=("$fc" "${flags[@]}" "${sdk[@]}" "${files[@]}" "${ldflags[@]}" -o solver)
    (export LC_ALL=C; printf '%q ' "${compile[@]}")
    printf '\n'
    (cd "$name" && "${compile[@]}")
    mv "$name/solver" "$dest/$name"
    printf 'Built %s\n' "$dest/$name"
done
