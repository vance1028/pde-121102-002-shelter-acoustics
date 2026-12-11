#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
case "${1:-}" in
    reference)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        "${CXX:-clang++-14}" -std=c++17 -O2 -Wall -Wextra -o build/reference fixture/calibration.cpp
        build/reference "samples/reference-$mode.csv"
        ;;
    inputs)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        "${CXX:-clang++-14}" -std=c++17 -O2 -Wall -Wextra -o build/case-input fixture/case_input.cpp
        build/case-input samples/scenarios.csv "$mode"
        ;;
    asan)
        "${CXX:-clang++-14}" -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer -fno-pie -no-pie -o build/reference-asan fixture/calibration.cpp
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/reference-asan samples/reference-normal.csv
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/reference-asan samples/reference-boundary.csv
        ;;
    *) echo 'Usage: sh run.sh reference normal|boundary or sh run.sh inputs normal|boundary or sh run.sh asan' >&2; exit 2;;
esac
