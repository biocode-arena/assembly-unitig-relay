#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
"${CXX:-g++}" -O3 -DNDEBUG -std=c++17 -fopenmp -pthread -static-libstdc++ -static-libgcc -s src.cpp -l:libz.so.1 -o assembler
chmod 755 assembler
