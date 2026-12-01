#!/bin/bash
# Compila REDONDITO para las GPU AMD MI210 (gfx90a) con amdflang y
# OpenMP offload, como build/build_amd.sh de SPECTER: sphp-gpu
# (src/sphp-gpu/), el manejo del dispositivo y de la memoria
# (src/memmgt/), el timer (src/utils/), las rutinas pseudoespectrales
# (src/pseudo/), las condiciones de borde (src/boundary/), la entrada
# y salida (src/mpiio/), las clases del solver (src/pdes/), las
# condiciones iniciales (src/ic/), el forzado (src/force/), los
# steppers (src/steppers/) y la prueba de la GPU contra la CPU (src/).
# Los módulos y los objetos quedan en build/amd/ y el ejecutable en
# bin/amd/; corre solo en un nodo con GPU. LAPACK sale de la OpenBLAS
# de gnu15, que está compilada con gfortran: por eso se enlaza también
# libgfortran, y las dos con rpath para encontrarlas al correr.
set -e
cd $(dirname $0)
module purge; module load rocm/7.2
module load llvm/22.0
module load openmpi5-rocm/5.0.7
module load fftw-gnu/3.3.11
FFTW=/opt/ohpc/pub/libs/gnu15/fftw/3.3.11
OPENBLAS=/opt/ohpc/pub/libs/gnu15/openblas/0.3.30/lib
GFORTRAN=/opt/ohpc/pub/compiler/gcc/15.2.0/lib64
SHTNS=$HOME/codigo/SHTNS
SP=../../src/sphp-gpu
FC="mpifort -cpp -O3 -funroll-loops -DGDOUBLE_PRECISION -DIKIND_=8"
FC="$FC -DCSIZE_=32 -DNSTRIP_=1 -DGHOST_GPU -DGPU_AMD"
FC="$FC -fopenmp --offload-arch=gfx90a -fopenmp-version=52"
FC="$FC -Wno-incompatible-implicit-interfaces"
FC="$FC -I$SP -I$FFTW/include -I$SHTNS/include"
LIBS="$SHTNS/lib/libshtns_cuda_omp.a -L$FFTW/lib -lfftw3_omp -lfftw3"
LIBS="$LIBS -L$ROCM_PATH/lib -lhipfft -lamdhip64 -lhiprtc -lstdc++ -lm"
LIBS="$LIBS -L$OPENBLAS -lopenblas -L$GFORTRAN -lgfortran"
LIBS="$LIBS -Wl,-rpath,$OPENBLAS -Wl,-rpath,$GFORTRAN"
mkdir -p build/amd bin/amd && cd build/amd
# La biblioteca, una sola vez
$FC -c ../../src/utils/gtimer_mod.f90 ../../src/memmgt/gdevice_mod.f90 \
  $SP/fprecision_mod.F90 $SP/gfft_bindings.F90 $SP/sphp_mod.F90 \
  $SP/fcgram_mod.f90 $SP/sphp_sca.F90 $SP/sphp_vec.F90 \
  ../../src/memmgt/gmem_mod.f90 ../../src/pseudo/pseudospec_mod.f90 \
  ../../src/memmgt/workspace.f90 ../../src/pseudo/pseudospec_hd.f90 \
  ../../src/pseudo/pseudospec_esc.f90 \
  ../../src/memmgt/gstate_mod.f90
$FC -I../../src/boundary -c ../../src/boundary/boundary_mod.f90
$FC -c ../../src/utils/gutils_mod.f90 ../../src/mpiio/binary_mod.f90 \
  ../../src/mpiio/binary_io.f90 ../../src/pdes/status_mod.f90 \
  ../../src/pdes/equation_base.f90 ../../src/steppers/gstepper_base.f90 \
  ../../src/steppers/canuto_stepper.f90 ../../src/steppers/stepper_factory.f90 \
  ../../src/pdes/hd_solver.f90 ../../src/pdes/heat_solver.f90 \
  ../../src/pdes/equation_factory.f90 \
  ../../src/ic/ic_base.f90 ../../src/ic/ic_velocity.f90 ../../src/ic/ic_factory.f90 \
  ../../src/force/force_base.f90 ../../src/force/force_velocity.f90 \
  ../../src/force/force_factory.f90
OBJ="gtimer_mod.o gdevice_mod.o fprecision_mod.o gfft_bindings.o"
OBJ="$OBJ sphp_mod.o fcgram_mod.o sphp_sca.o sphp_vec.o gmem_mod.o"
OBJ="$OBJ pseudospec_mod.o workspace.o pseudospec_hd.o pseudospec_esc.o boundary_mod.o"
OBJ="$OBJ gstate_mod.o"
OBJ="$OBJ gutils_mod.o binary_mod.o binary_io.o status_mod.o"
OBJ="$OBJ equation_base.o gstepper_base.o canuto_stepper.o stepper_factory.o"
OBJ="$OBJ hd_solver.o heat_solver.o equation_factory.o ic_base.o ic_velocity.o ic_factory.o"
OBJ="$OBJ force_base.o force_velocity.o force_factory.o"
$FC ../../src/prueba_gpu.f90 $OBJ $LIBS -o ../../bin/amd/prueba_gpu
