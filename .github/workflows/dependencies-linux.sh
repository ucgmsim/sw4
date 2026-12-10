#!/usr/bin/env bash

set -eu -o pipefail

sudo apt-get update

sudo apt-get install libproj-dev libhdf5-mpi-dev libfftw3-dev libfftw3-mpi-dev liblapack-dev python3-h5py libcurl3-dev

# HiGHS, which Ubuntu does not package
"$(dirname "$0")/../ci/install-highs.sh"
