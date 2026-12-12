#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build out
CXX="${CXX:-clang++-14}"
case "${1:-}" in
    reference)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        "$CXX" -std=c++17 -O2 -Wall -Wextra -o build/reference fixture/calibration.cpp
        build/reference "samples/reference-$mode.csv"
        ;;
    inputs)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        "$CXX" -std=c++17 -O2 -Wall -Wextra -o build/case-input fixture/case_input.cpp
        build/case-input samples/scenarios.csv "$mode"
        ;;
    verify)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        "$CXX" -std=c++17 -O2 -Wall -Wextra -Isrc -o build/fieldtool src/main.cpp
        build/fieldtool verify "samples/reference-$mode.csv" "out/verify-$mode"
        ;;
    solve)
        mode=${2:-boundary}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        "$CXX" -std=c++17 -O2 -Wall -Wextra -Isrc -o build/fieldtool src/main.cpp
        build/fieldtool solve samples/scenarios.csv "$mode" "out/$mode"
        ;;
    asan)
        "$CXX" -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer -fno-pie -no-pie -o build/reference-asan fixture/calibration.cpp
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/reference-asan samples/reference-normal.csv
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/reference-asan samples/reference-boundary.csv
        ;;
    asan-tool)
        "$CXX" -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer -fno-pie -no-pie -Isrc -o build/fieldtool-asan src/main.cpp
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/fieldtool-asan verify samples/reference-normal.csv out/verify-normal
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/fieldtool-asan verify samples/reference-boundary.csv out/verify-boundary
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/fieldtool-asan solve samples/scenarios.csv normal out/normal
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/fieldtool-asan solve samples/scenarios.csv boundary out/boundary
        echo "asan-tool: all runs clean"
        ;;
    *) echo 'Usage: sh run.sh reference normal|boundary | inputs normal|boundary | verify normal|boundary | solve normal|boundary | asan | asan-tool' >&2; exit 2;;
esac
