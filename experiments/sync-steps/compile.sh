#!/bin/bash
set -eu
mkdir -p build inputs results
python3 thresholds.py
sep=$(python3 -c 'import decimal as d;d.getcontext().prec=70;print(int(d.Decimal(2)**d.Decimal("93.240504"))+1)')
for n in "$@";do g++ -O3 -std=c++17 -Wall -Wextra -march=native -DSEP="\"$sep\"" "$n.cpp" -o "build/$n";done
