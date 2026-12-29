#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
bash compile.sh synchronized boundary path broad persistence residual joint recheck draw_h draw
python3 encode.py A B C D E F
build/boundary > build/boundary.txt
for s in A B C; do build/recheck "$s"; done
python3 recheck.py
for s in A B C ABC; do build/synchronized "$s" G; done
for s in A B C D E ABCDE; do build/synchronized "$s" H; done
python3 profiles.py setup
for s in A B C D E; do
    build/path "$s"
    build/broad "$s"
    build/persistence "$s"
    build/residual "$s"
done
python3 first.py
python3 steps.py
python3 strict.py
python3 profiles.py
python3 findings.py
python3 residual.py
build/persistence F
build/residual F
python3 holdout.py
for s in A B C D E F; do build/joint "$s"; done
python3 joint.py
python3 verify.py
python3 verify.py ABCDEF
python3 check_final.py
python3 combine.py
python3 crosscheck.py
