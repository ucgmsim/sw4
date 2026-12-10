#!/usr/bin/env bash
# Build and install HiGHS, the LP solver of the minimax Q(f) attenuation fit.
# Ubuntu 24.04 does not package it.
#
#   .github/ci/install-highs.sh [prefix]     (default $HOME/.local/highs)
#
# A static library, built with the system gcc (its C++ ABI is what every CI
# toolchain links against). Skips the build if the prefix already holds this
# version, so a cached prefix is reused. Under GitHub Actions it exports
# CMAKE_PREFIX_PATH (for CMake) and HIGHSROOT (for the Makefile) to later steps.
set -eu -o pipefail

# Keep in step with the Spack recipe, spack-env/repo/spack_repo/sw4_ucgmsim/packages/highs/package.py
version=${HIGHS_VERSION:-1.16.1}
prefix=${1:-$HOME/.local/highs}

if [ -f "$prefix/.version" ] && [ "$(cat "$prefix/.version")" = "$version" ]; then
  echo "HiGHS $version already in $prefix"
else
  src=$(mktemp -d)
  curl -fsSL "https://github.com/ERGO-Code/HiGHS/archive/refs/tags/v$version.tar.gz" \
    | tar -xz -C "$src" --strip-components=1
  # without the workflow's compiler launcher: on a cache miss this runs before
  # the tests job installs ccache
  CC=gcc CXX=g++ env -u CMAKE_C_COMPILER_LAUNCHER -u CMAKE_CXX_COMPILER_LAUNCHER \
    cmake -S "$src" -B "$src/build" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF -DZLIB=OFF
  cmake --build "$src/build" --parallel "$(nproc)"
  cmake --install "$src/build"
  echo "$version" > "$prefix/.version"
  rm -rf "$src"
fi

if [ -n "${GITHUB_ENV:-}" ]; then
  echo "CMAKE_PREFIX_PATH=$prefix${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}" >> "$GITHUB_ENV"
  echo "HIGHSROOT=$prefix" >> "$GITHUB_ENV"
fi
