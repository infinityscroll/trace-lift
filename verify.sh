#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
nice -n 17 c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic verify.cpp -o build/verify
nice -n 17 ./build/verify "$@"
