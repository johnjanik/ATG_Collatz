#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
bash compile.sh draw draw_h
for pair in A:802312620 B:1927347710 C:3284248120; do
    s=${pair%:*}
    build/draw 64 4096 "${pair#*:}" > "build/test-$s.csv" 2> "build/test-$s.log"
    cmp "inputs/$s.csv" "build/test-$s.csv"
    echo "$s matched"
done
for pair in D:1905084697 E:2674389439 F1:5538907211 F2:5918298467; do
    s=${pair%:*}
    n=49152
    if [[ "$s" == F* ]]; then n=40960; fi
    build/draw_h "$n" "${pair#*:}" > "build/test-$s.csv" 2> "build/test-$s.log"
    cmp "sampling/$s.log" "build/test-$s.log"
    if [[ "$s" != F* ]]; then
        cmp "inputs/$s.csv" "build/test-$s.csv"
        echo "$s matched"
    fi
done
{ cat build/test-F1.csv; tail -n +2 build/test-F2.csv; } > build/test-F.csv
cmp inputs/F.csv build/test-F.csv
echo "F matched"
