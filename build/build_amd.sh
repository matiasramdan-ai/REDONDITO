#!/bin/bash
# Example that builds REDONDITO with OpenMP offload for the AMD GPUs
# (gfx90a) with ROCm amdflang, in double precision only, the one of
# SHTns. A GPU-aware MPI library is needed.
# Usage: build_amd.sh
# P_GPU implies P_HYBRID and selects the sphp-gpu backend (hipFFT and
# SHTns with HIP). OpenBLAS is the one of gnu15, built with gfortran,
# so it needs the path to libgfortran.
# The binary goes to REDONDITO/bin/amd; the build tree to build/amd.
set -e
SRC=$(cd $(dirname $0)/.. && pwd)
BLD=$SRC/build/amd
module purge; module load rocm/7.2
module load llvm/22.0 openmpi5-rocm/5.0.7 cmake/4.1.2 fftw-gnu/3.3.11
export ROCM_PATH=/opt/ohpc/pub/utils/rocm/7.2/rocm-7.2.3
OPENBLAS=/opt/ohpc/pub/libs/gnu15/openblas/0.3.30
GFORTRAN=/opt/ohpc/pub/compiler/gcc/15.2.0/lib64
mkdir -p $BLD && cd $BLD
CC=amdclang FC=mpifort cmake $SRC \
  -DFFTW3_ROOT=/opt/ohpc/pub/libs/gnu15/fftw/3.3.11 \
  -DSHTNS_ROOT=$HOME/codigo/SHTNS \
  -DP_GPU=ON -DGPU_VENDOR=AMD -DGPU_ARCH=gfx90a -DROCM_PATH=$ROCM_PATH \
  -DCMAKE_PREFIX_PATH=$OPENBLAS -DBLA_VENDOR=OpenBLAS \
  -DCMAKE_EXE_LINKER_FLAGS="-Wl,-rpath-link,$GFORTRAN -Wl,-rpath,$GFORTRAN" \
  -DBIN_DIR=$SRC/bin/amd
make -j 16
