#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${CXX:-g++}" -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -ffp-contract=fast main.cpp -o folioclade
