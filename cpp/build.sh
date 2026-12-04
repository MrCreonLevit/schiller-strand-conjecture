#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
g++ -O3 -march=native -fopenmp -shared -fPIC -std=c++17 \
    -Wall -Wextra -Wno-unused-parameter \
    "$DIR/mcmc_kernel.cpp" "$DIR/clasp_kernel.cpp" "$DIR/tighten_kernel.cpp" \
    -o "$DIR/libstrand_sim.so"
echo "Built $DIR/libstrand_sim.so successfully."
