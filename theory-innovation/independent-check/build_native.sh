#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build
CXXFLAGS="-O3 -std=c++11 -march=native"
FFLAGS="-O3 -fdefault-real-8 -march=native"
g++ $CXXFLAGS native/dmp_native.cpp -o build/dmp_native
g++ $CXXFLAGS -I external/NuFast_2024/c++ native/nufast_cpp_driver.cpp external/NuFast_2024/c++/NuFast_lib.cpp -o build/nufast_cpp
gfortran $FFLAGS external/NuFast_2024/f/NuFast_lib.f90 native/nufast_fortran_driver.f90 -o build/nufast_fortran -J build
{
  echo "CXXFLAGS=$CXXFLAGS"
  echo "FFLAGS=$FFLAGS"
  g++ --version | head -1
  gfortran --version | head -1
} > build/compiler_info.txt
echo "built:"
ls -l build/dmp_native build/nufast_cpp build/nufast_fortran
