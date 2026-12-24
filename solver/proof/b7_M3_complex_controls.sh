#!/usr/bin/env bash
# The controls of proof/B7_M3_complex.md 5: each must exit with the code in the second column. From solver/proof; about 10 min on one process.
#   bash b7_M3_complex_controls.sh RAW OUT.json     RAW: the folder of the records of b7_M3_complex.sh (b = 1.5e-9)
set -u
RAW=$1; OUTJ=$2
PY=${PYTHON:-python3}
N="nice -n 10 $PY b7_M3_complex.py"
rows=""
c() { local name=$1 want=$2; shift 2; "$@" > /tmp/ctl.$$.out 2>&1; local rc=$?; echo "$name: exit $rc (want $want): $(tail -n 1 /tmp/ctl.$$.out | cut -c1-160)"; rows="$rows$name|$want|$rc\n"; }
c "tube 1e-9, clean" 0 $N tube --box=1e-9
c "tube 1e-9, real corners at complex points" 1 $N tube --box=1e-9 --mutate=corners
c "tube 1e-9, lemma6_tube_box --mutate=jet" 1 $N tube --box=1e-9 --tmut=jet
c "tube 1.5e-6 (1000 x 1.5e-9): the tube alone" 0 $N tube --box=1.5e-6
c "label flow 1.5e-6 (1000 x 1.5e-9)" 1 $N exec j1_labelflow_M3_rev.py flow --M=3 --ustar=0.00855 --z1=5.042898757493765e-4 --box=1.5e-6 --tubefac=12101762
c "label flow M = 1, 2e-3 (1000 x 2e-6)" 1 $N exec j1_labelflow_M3_rev.py flow --M=1 --ustar=0.00919681 --z1=0.0005 --rp=0.141 --box=2e-3 --tubefac=149152302910
c "reflect, clean" 0 $N reflect
c "reflect, conj y+ kept at complex p" 1 $N reflect --mutate=conj
c "growth eta = 5.7e-9, clean" 0 $N growth --eta=5.7e-9
c "growth eta = 1e-2, clean" 0 $N growth --eta=1e-2
c "growth eta = 1e-2, factor left out" 1 $N growth --eta=1e-2 --mutate=nogrowth
c "M = 1 start vs record, clean" 0 $N m1start --tubefac=13062
c "M = 1 start vs record, bar 0.999" 1 $N m1start --tubefac=13062 --bar=0.999
c "points vs the complex record" 0 $N pointcmp --pts=$(ls $RAW/points/seg_pt?.json | tr '\n' ',' | sed 's/,$//') --rec=$RAW/seg_cx_1.5e-9_0.00855.json
c "points vs the REAL record" 1 $N pointcmp --pts=$(ls $RAW/points/seg_pt?.json | tr '\n' ',' | sed 's/,$//') --rec=j1_close_M3_seg_0.00855.json
c "flow at points vs the complex record" 0 $N flowcmp --pts=$RAW/points/flow_pt2.json,$RAW/points/flow_pt5.json --rec=$RAW/flow_cx_1.5e-9_0.00855_nofar.json
c "flow at points, record radii x 1e-4" 1 $N flowcmp --pts=$RAW/points/flow_pt2.json,$RAW/points/flow_pt5.json --rec=$RAW/flow_cx_1.5e-9_0.00855_nofar.json --shrink=1e-4
c "H2 paths (targets 0.0045, 0.00855) at points vs the complex records" 0 $N rowcmp --pts=$RAW/points/path_pt2.json,$RAW/points/path_pt5.json --rec=$RAW/path_cx_1.5e-9_J1.json,$RAW/path_cx_1.5e-9_U.json
c "H2 paths at points vs the REAL records" 1 $N rowcmp --pts=$RAW/points/path_pt2.json,$RAW/points/path_pt5.json --rec=j1_close_M3_path.json,b7_M3_path_far.json
c "b7cx at ln n = 128.4, clean" 0 $N b7cx --work=$RAW/work_1.5e-9 --box=1.5e-9 --tubefac=12060 --lnn=128.4
c "b7cx at ln n = 128.4, C_E x 1e6" 1 $N b7cx --work=$RAW/work_1.5e-9 --box=1.5e-9 --tubefac=12060 --lnn=128.4 --mutate=E1e6
c "b7cx at ln n = 128.3, clean (no n passes below 128.4)" 1 $N b7cx --work=$RAW/work_1.5e-9 --box=1.5e-9 --tubefac=12060 --lnn=128.3 --mutate=clean
"$PY" - "$OUTJ" <<PYEOF
import json, sys
rows = [r.split("|") for r in """$(printf "$rows")""".strip().split("\n")]
json.dump([dict(control=n, want=int(w), got=int(g), ok=(w == g)) for n, w, g in rows], open(sys.argv[1], "w"), indent=1)
print("controls as wanted:", sum(w == g for n, w, g in rows), "of", len(rows))
PYEOF
