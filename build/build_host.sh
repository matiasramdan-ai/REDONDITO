#!/bin/bash
# Builds REDONDITO for the host with gfortran (pure MPI: hybrid MPI+OpenMP
# without GPUs is still blocked in UserConfig.cmake), in double
# precision only, the one of SHTns.
# Usage: build_host.sh
# The binary goes to REDONDITO/bin (BIN_DIR); the build tree to
# build/host. Run from any directory.
set -e
SRC=$(cd $(dirname $0)/.. && pwd)
BLD=$SRC/build/host
module purge; module load gnu15 openmpi5 cmake/4.1.2 fftw/3.3.11 openblas/0.3.30
mkdir -p $BLD && cd $BLD
CC=gcc FC=gfortran cmake $SRC \
  -DFFTW3_ROOT=/opt/ohpc/pub/libs/gnu15/fftw/3.3.11 \
  -DSHTNS_ROOT=$HOME/codigo/SHTNS \
  -DP_GPU=OFF -DBIN_DIR=$SRC/bin
make -j 16
