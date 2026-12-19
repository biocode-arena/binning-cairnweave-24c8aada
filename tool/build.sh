#!/bin/sh
set -eu
cd "$(dirname "$0")"
${CXX:-g++} -std=c++17 -O3 -fno-math-errno -DNDEBUG -fopenmp -Wall -Wextra main.cpp -l:libz.so.1 -o cairn
