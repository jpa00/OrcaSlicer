#!/usr/bin/env bash
# Builds the Orca dependencies, the feature build and the unmodified baseline build
# out of tree, under $ORCA_BUILD_ROOT. The build trees must live on a filesystem that
# supports symlinks (GMP's configure needs them), so they are kept out of the source tree.
#
# Usage: tests/paint_depth/build.sh [deps] [orca] [tests] [baseline]   (no args = all)
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CODE=$(cd "$HERE/../.." && pwd)
TOOLS=${ORCA_TOOLS_DIR:-$(cd "$CODE/../tools" && pwd)}
export ORCA_BUILD_ROOT=${ORCA_BUILD_ROOT:-/home/agent/orca-build}
export PATH="$TOOLS/cmake/bin:$TOOLS/ninja:$PATH"
export CMAKE_POLICY_VERSION_MINIMUM=3.5    # same cmake 4.x workaround as build_linux.sh
# Commit the feature branch is based on; the baseline build is made from it.
# The upstream release the branch is built on (its newest v* tag): the branch follows releases, not upstream main.
BASELINE_REV=${BASELINE_REV:-$(git -C "$CODE" describe --tags --abbrev=0 --match 'v[0-9]*' HEAD)}

DEPS_BUILD="$ORCA_BUILD_ROOT/deps-build"
DEPS_PREFIX="$DEPS_BUILD/OrcaSlicer_dep/usr/local"
# At most JOBS concurrent compile jobs, and every build step is pinned to JOBS CPUs (taskset), so
# tools that size their own parallelism from the CPU count (the dependency builds) stay within it.
JOBS=${JOBS:-7}
export CMAKE_BUILD_PARALLEL_LEVEL=$JOBS MAKEFLAGS=-j$JOBS
CPUS="0-$((JOBS - 1))"
limit() { taskset -c "$CPUS" "$@"; }

steps=("$@")
[[ ${#steps[@]} -eq 0 ]] && steps=(deps orca tests baseline)

# ORCA_BUNDLED_UV_EXECUTABLE: a path that does not exist stops the configure from downloading uv
# (a Python package installer bundled for the plugin runtime); Orca then builds without it.
configure_orca() { # <source dir> <build dir> [extra cmake args]
    local src=$1 bld=$2; shift 2
    limit cmake -S "$src" -B "$bld" -G "Ninja Multi-Config" \
        -DSLIC3R_PCH=ON -DORCA_TOOLS=ON -DBUILD_TESTS=ON \
        -DDEP_BUILD_DIR="$DEPS_BUILD" -DCMAKE_PREFIX_PATH="$DEPS_PREFIX" \
        -DORCA_BUNDLED_UV_EXECUTABLE=not-bundled "$@"
}

for step in "${steps[@]}"; do
    case $step in
    deps)
        # Configure from outside the git checkout: deps/CMakeLists.txt otherwise prefixes the
        # patch commands with a --directory path relative to the checkout, which breaks when the
        # build tree is not inside it.
        (cd "$ORCA_BUILD_ROOT" && limit cmake -S "$CODE/deps" -B "$DEPS_BUILD" -G Ninja -DDEP_DOWNLOAD_DIR="$ORCA_BUILD_ROOT/DL_CACHE")
        limit cmake --build "$DEPS_BUILD" -j1   # each dependency builds itself in parallel (at most JOBS CPUs)
        ;;
    orca)
        configure_orca "$CODE" "$ORCA_BUILD_ROOT/build"
        limit cmake --build "$ORCA_BUILD_ROOT/build" --config Release --target OrcaSlicer -j "$JOBS"
        ;;
    tests)
        configure_orca "$CODE" "$ORCA_BUILD_ROOT/build"
        limit cmake --build "$ORCA_BUILD_ROOT/build" --config Release --target tests/all -j "$JOBS"
        ;;
    baseline)
        src="$ORCA_BUILD_ROOT/baseline-src"
        if [[ ! -d $src/.git ]]; then
            git clone -q --no-checkout "$CODE" "$src"
        fi
        git -C "$src" fetch -q "$CODE" "$BASELINE_REV"
        git -C "$src" checkout -q --force "$BASELINE_REV"
        configure_orca "$src" "$ORCA_BUILD_ROOT/build-baseline" -DBUILD_TESTS=OFF
        limit cmake --build "$ORCA_BUILD_ROOT/build-baseline" --config Release --target OrcaSlicer -j "$JOBS"
        ;;
    *) echo "unknown step $step" >&2; exit 2 ;;
    esac
done
