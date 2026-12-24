#!/usr/bin/env bash
# B8(3)'s side of the closing over the complex box |Re|, |Im| <= B: LC(3)'s arc scan and Lipschitz contraction at ln n = 82, (H8)(ii), the J-arc
# (b7_M3_complex.py jarc widens b8m3_lcj.py's box guard to B). From solver/proof; about 3 min. bash b7_M3_complex_b8.sh OUT B
set -u
OUT=$1; B=$2
PY=${PYTHON:-python3}
mkdir -p "$OUT/b8"
step() { local f=$1; shift; if [ -s "$f" ]; then echo "skip $f"; else echo "run $*"; "$@" > "${f%.*}.log" 2>&1; echo "exit $? $f" >> "$OUT/done_$B.txt"; fi; }
step "$OUT/b8/lc_scan_${B}_L82.jsonl" nice -n 10 $PY b8m3_lc.py scan 82 --box=$B --outer=arc --out="$OUT/b8/lc_scan_${B}_L82.jsonl"
step "$OUT/b8/lc_lip_${B}_L82.jsonl" nice -n 10 $PY b8m3_lc.py lip 82 --box=$B --outer=arc --out="$OUT/b8/lc_lip_${B}_L82.jsonl" --lipout="$OUT/b8/lip_${B}_L82.json"
step "$OUT/b8/h8_cx_$B.json" nice -n 10 $PY b8m3_h8.py 66,73,82,100 --box=$B --d0=2.43e7 --json="$OUT/b8/h8_cx_$B.json"
step "$OUT/b8/lcj_arc_cx_${B}_L82.json" nice -n 10 $PY b7_M3_complex.py jarc --box=$B --log="$OUT/b8/lc_lip_${B}_L82.jsonl" --L0=82 --json="$OUT/b8/lcj_arc_cx_${B}_L82.json"
