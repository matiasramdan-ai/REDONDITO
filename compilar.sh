#!/bin/bash
# Compila REDONDITO con gfortran en el login de sakura: la fftp de
# SPECTER que se va convirtiendo en sphp (src/sphp/), el timer
# (src/utils/), el manejo de memoria (src/memmgt/), las rutinas
# pseudoespectrales (src/pseudo/), las condiciones de borde
# (src/boundary/) y las pruebas (src/). LAPACK, para las matrices de
# boundary, sale de OpenBLAS. Los módulos y los objetos quedan en
# build/ y los ejecutables en bin/.
set -e
cd $(dirname $0)
module purge; module load gnu15 openmpi5 fftw/3.3.11 openblas/0.3.30
FFTW=/opt/ohpc/pub/libs/gnu15/fftw/3.3.11
OPENBLAS=/opt/ohpc/pub/libs/gnu15/openblas/0.3.30
SHTNS=$HOME/codigo/SHTNS
SP=../src/sphp
FC="mpifort -cpp -O3 -DGDOUBLE_PRECISION -DIKIND_=8 -DCSIZE_=32"
FC="$FC -DNSTRIP_=1 -I$SP -I$FFTW/include -I$SHTNS/include"
LIBS="$SHTNS/lib/libshtns_omp.a -L$FFTW/lib -lfftw3_omp -lfftw3"
LIBS="$LIBS -L$OPENBLAS/lib -lopenblas -lgomp -lm"
mkdir -p build bin && cd build
# La biblioteca, una sola vez
$FC -c ../src/utils/gtimer_mod.f90 $SP/fprecision_mod.F90 \
  $SP/sphp_mod.F90 $SP/fcgram_mod.f90 $SP/sphp_sca.F90 \
  $SP/sphp_vec.F90 ../src/memmgt/gdevice_mod.f90 \
  ../src/memmgt/gmem_mod.f90 ../src/pseudo/pseudospec_mod.f90 \
  ../src/memmgt/workspace.f90 ../src/pseudo/pseudospec_hd.f90 \
  ../src/memmgt/gstate_mod.f90
$FC -I../src/boundary -c ../src/boundary/boundary_mod.f90
OBJ="gtimer_mod.o fprecision_mod.o sphp_mod.o fcgram_mod.o sphp_sca.o"
OBJ="$OBJ sphp_vec.o gdevice_mod.o gmem_mod.o pseudospec_mod.o"
OBJ="$OBJ workspace.o pseudospec_hd.o boundary_mod.o gstate_mod.o"
# Una prueba por ejecutable
for p in prueba_sphp prueba_vec prueba_z prueba_3d prueba_pseudo \
  prueba_boundary; do
  $FC ../src/$p.f90 $OBJ $LIBS -o ../bin/$p
done
