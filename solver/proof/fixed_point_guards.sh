#!/bin/bash
# The five guards of #1155, each with the verdict it must give and its mutation. From solver/proof/.
#   1 kmin     fixed_point_M.run_M: the detected first orders of the residual numerators are exactly N (p, v) and N - 1 (c)
#   2 diag     fixed_point_M.run_M: 3/2 - M max|Im w| >= 0 for the diag splitting on the parameter box
#   3 g0       lemma6b1_cover_M.py check: G0's radius g0 >= 1 / (R+ sin G0_ANG) and lemma S holds at rp over a box with the cover's
#              (its controls also assert the reason: lemma S not established, not holding, the cover too wide, the default h)
#   4 order    the Lohner order in the outputs: lemma6b1_cover_M.py (ray.json, rows) and lemma6_jump_M.py (--save-B, --json)
#   5 0 in q   validated_int.require_zero_in_q, in the steps of the three Lohner classes (lohner_guard_check.py)
#   6 c1 tol   lemma6b1_cover_M.py c1check: its tolerance scales with h, so --mutate=nov fires at the excited zeros' h = 1e-11 and
#              at the fundamental zero's down to h = 1e-13 (#1081); with the earlier fixed 1e-11 it does not fire at 1e-11. At the
#              excited zeros it does not fire at 1e-13 (excited 2: nor at 1e-12): the centre set's radius does not shrink with h
# RAW is the raw-data clone (default ../../../choptuik-large-d-raw), for the box file of I103 and the B of I184 (guard 4)
# and the C^1 rays of the excited zeros in I1079-macm3 (guard 6).
# Exit 0 if every verdict is as expected and no control was skipped, 1 if one is unexpected, 2 if every control that ran
# is as expected but some were skipped (the raw clone is missing): not a full pass. The mutations of fixed_point_M.py
# exit 0 when the guard catches them; the kmin mutation must also leave low_ok true and struct_ok false, and exits 3
# against a copy with the old rule restored.
PY=${PY:-python3}
RAW=${RAW:-../../../choptuik-large-d-raw}
bad=0
skipped=0
T=$(mktemp)
D=$(mktemp -d)
only() { [ -z "${ONLY:-}" ] || [[ $1 =~ $ONLY ]]; }   # ONLY=<regex of labels> runs those controls alone
expect() {      # expect <exit status wanted> <label> <command ...>
    only "$2" || return 0
    local want=$1 label=$2; shift 2
    "$@" > "$T" 2>&1; local rc=$?
    local ok=OK; [ "$rc" = "$want" ] || { ok=UNEXPECTED; bad=1; }
    echo "$label: exit $rc (wanted $want) $ok   $(tail -1 "$T" | cut -c1-140)"
}
expect_out() {  # expect_out <exit status wanted> <label> <text the output must contain> <command ...>
    only "$2" || return 0
    local want=$1 label=$2 text=$3; shift 3
    "$@" > "$T" 2>&1; local rc=$?
    local ok=OK; { [ "$rc" = "$want" ] && grep -q -- "$text" "$T"; } || { ok=UNEXPECTED; bad=1; }
    echo "$label: exit $rc (wanted $want, output with \"$text\") $ok   $(tail -1 "$T" | cut -c1-110)"
}
jsonkey() { "$PY" -c "import json, sys; print(','.join(json.load(open(sys.argv[1]))[sys.argv[2]]))" "$1" "$2"; }

# 1 and 2: fixed_point_M.py at M = 3 and 5, the start-data configuration (diag, ray 5 pi / 16)
expect 0 "1+2 clean, M = 3 diag" "$PY" fixed_point_M.py --M=3 --diag --arg=5pi/16 --r0=0.0741
expect 0 "1+2 clean, M = 5 diag" "$PY" fixed_point_M.py --M=5 --diag --arg=5pi/16 --r0=0.0622
expect 0 "1 mutation kmin, M = 3 (caught)" "$PY" fixed_point_M.py --M=3 --diag --arg=5pi/16 --r0=0.0741 --mutate=kmin
expect 0 "1 mutation kmin, M = 5 (caught)" "$PY" fixed_point_M.py --M=5 --diag --arg=5pi/16 --r0=0.0622 --mutate=kmin
# guard 1 removed: the same mutation against a copy with the old rule min(kmins) >= N - 1 must NOT be caught (exit 3)
mkdir "$D/oldrule"
sed 's/^    struct_ok = list(kmins) == expect$/    struct_ok = min(kmins) >= N - 1/' fixed_point_M.py > "$D/oldrule/fixed_point_M.py"
if cmp -s fixed_point_M.py "$D/oldrule/fixed_point_M.py"; then echo "1 old-rule copy equals fixed_point_M.py: UNEXPECTED"; bad=1; fi
PYTHONPATH=$PWD expect 3 "1 mutation kmin, guard 1 removed, M = 3 (not caught)" "$PY" "$D/oldrule/fixed_point_M.py" --M=3 --diag --arg=5pi/16 --r0=0.0741 --mutate=kmin
PYTHONPATH=$PWD expect 3 "1 mutation kmin, guard 1 removed, M = 5 (not caught)" "$PY" "$D/oldrule/fixed_point_M.py" --M=5 --diag --arg=5pi/16 --r0=0.0622 --mutate=kmin
expect 0 "2 mutation diagkernel, M = 3 (caught)" "$PY" fixed_point_M.py --M=3 --arg=5pi/16 --r0=0.0741 --mutate=diagkernel
expect 0 "2 mutation diagkernel, M = 5 (caught)" "$PY" fixed_point_M.py --M=5 --arg=5pi/16 --r0=0.0622 --mutate=diagkernel

# 3 and 4: the covering check on the M = 3 certificate's runs
P3=$(jsonkey lemma6b1_runs_M3_cert/ray.json x)
C="$PY lemma6b1_cover_M.py check --M=3 --h=1.1e-9 --x=$P3"
expect 0 "3+4 clean check, stored runs" $C --tag=_cert
expect 3 "3 mutation: g0 x 0.99" $C --tag=_cert --mutate=g0
expect_out 3 "3 mutation: rp = 0.3 (lemma S not established)" "is not established" $C --tag=_cert --rp=0.3
expect_out 3 "3 mutation: rp = 0.15 (lemma S does not hold)" "does not hold" $C --tag=_cert --rp=0.15
expect_out 3 "3 mutation: h = 2e-6 (cover not inside lemma S's box)" "is not inside" "$PY" lemma6b1_cover_M.py check --M=3 --h=2e-6 --x=$P3 --tag=_cert
expect_out 0 "3 the default h = 1e-6 is not refused" "-> None" "$PY" -c 'import lemma6b1_cover_M as L; print("g0_problem(3, 1e-6) ->", L.g0_problem(3, "1e-6"))'
expect_out 0 "3 mutation: h = 1.0000000001e-6 (1e-10 above lemma S's box)" "is not inside" "$PY" -c 'import lemma6b1_cover_M as L; print("g0_problem(3, 1.0000000001e-6) ->", L.g0_problem(3, "1.0000000001e-6"))'
expect_out 0 "3 mutation: G0_ANG = 0.39 (the sector's angle is read from lemma6b1_cover)" "is below 1 / (R+ sin 0.39)" "$PY" -c 'import lemma6b1_cover as C, lemma6b1_cover_M as L; C.G0_ANG = "0.39"; print("g0_problem(3, 1e-6) ->", L.g0_problem(3, "1e-6"))'
"$PY" - "$D" <<'EOF'
import json, os, shutil, sys
src, d = "lemma6b1_runs_M3_cert", sys.argv[1]
rows = sorted(f for f in os.listdir(src) if f.startswith("row_"))
# name: (ray.json's order, the orders of the row files); None removes the key, as in a run made before #1155
cases = {"same": (12, {"row_00.json": 12}), "differ": (12, {"row_00.json": 24}),
         "ray_unrecorded_rows24": (None, dict.fromkeys(rows, 24)), "ray_unrecorded_rows12": (None, dict.fromkeys(rows, 12)),
         "all24": (24, dict.fromkeys(rows, 24))}
for name, (ray_o, row_o) in cases.items():
    dst = os.path.join(d, name)
    shutil.copytree(src, dst)
    for f, o in {"ray.json": ray_o, **row_o}.items():
        j = json.load(open(os.path.join(dst, f)))
        if o is None:
            del j["lohner_order"]
        else:
            j["lohner_order"] = o
        json.dump(j, open(os.path.join(dst, f), "w"))
EOF
expect 0 "4 orders recorded and equal (ray.json 12, row_00 12)" $C --runsdir=$D/same
expect 3 "4 mutation: ray.json 12, row_00.json 24" $C --runsdir=$D/differ
expect_out 3 "4 mutation: ray.json not recorded, every row 24" "ray.json not recorded" $C --runsdir=$D/ray_unrecorded_rows24
expect_out 0 "4 ray.json not recorded, every row 12 (a stored run, accepted)" "Lohner order: 12, 12 of 13" $C --runsdir=$D/ray_unrecorded_rows12
expect_out 0 "4 every run recorded at 24 (the order printed is 24)" "Lohner order: 24, 13 of 13" $C --runsdir=$D/all24

# 4: lemma 6a's saved B carries its order, and --load-B refuses an LOHNER_ORDER that is another
B184=$RAW/I184-macm3/B_M5_sub1e-18_phat.json
BOX103=$RAW/I103-macm3/A_M2_6a_M5_sub1e-18.json
if [ -f "$B184" ] && [ -f "$BOX103" ]; then
    P5=$(jsonkey $RAW/I103-macm3/A_M2_6a_M5_sub1e-18.json p)
    "$PY" - "$RAW/I184-macm3/B_M5_sub1e-18_phat.json" "$D" <<'EOF'
import json, os, sys
sb = json.load(open(sys.argv[1]))
for o in (24, 20):
    json.dump(dict(sb, lohner_order=o), open(os.path.join(sys.argv[2], f"B_order{o}.json"), "w"))
EOF
    J="$PY lemma6_jump_M.py --M=5 --box=$RAW/I103-macm3/A_M2_6a_M5_sub1e-18.json --x=$P5 --rp=0.08 --k=20"
    LOHNER_ORDER=24 expect 0 "4 --load-B, B made at order 24, LOHNER_ORDER = 24" $J --load-B=$D/B_order24.json
    LOHNER_ORDER=24 expect 1 "4 mutation: B made at order 20, LOHNER_ORDER = 24 (refused)" $J --load-B=$D/B_order20.json
    expect_out 1 "4 mutation: B without lohner_order (refused)" "records no Lohner order" $J --load-B=$B184
else
    echo "4 --load-B controls (3): SKIPPED, $B184 or $BOX103 is missing (clone the raw-data repository, or set RAW)"
    skipped=3
fi

# 4: a firing Lohner guard is not the expected failure of --mutate=swap. The fault moves q[0] off 0 in every step of
# validated_int.Lohner (as lohner_guard_check.py does), so require_zero_in_q fires inside lemma6_jump_M.py.
FAULT='import sys, validated_int as VI, lemma6_jump_M as J
from flint import arb
step = VI.Lohner.step
def moved(self, leg, t0, h):
    self.q[0] = arb(1, 1e-12)
    return step(self, leg, t0, h)
VI.Lohner.step = moved
sys.exit(J.main())'
expect_out 2 "4 mutation: a firing guard under --mutate=swap" "Lohner guard fired" "$PY" -c "$FAULT" --M=3 --pilot=1e-10 --mutate=swap
expect_out 2 "4 a firing guard, no mutation" "Lohner guard fired" "$PY" -c "$FAULT" --M=3 --pilot=1e-10
expect_out 0 "4 --mutate=swap without the fault: its own failure" "step size underflow" "$PY" lemma6_jump_M.py --M=3 --pilot=1e-10 --mutate=swap

# 5: the Lohner classes
expect 0 "5 lohner_guard_check.py" "$PY" lohner_guard_check.py
# 6: c1check's tolerance scales with h. The fundamental zero's (h = 1.1e-9) and M = 5's (h = 1e-18) stay at 1e-11. At the excited
# zeros (h = 1e-11) a fixed 1e-11 hides the missing omega column at rows 1 and 6, so --mutate=nov could not fire there.
# step5_inventory's cover_M3_h11_* and cover_M3_h13_* run the fundamental centre at 1e-11 and 1e-13. Below 1e-13 c1_tol is
# 1e-11 again and nothing fires. At the excited centres the control does not fire at 1e-13 (proof/A_lemmas_M.md)
expect_out 0 "6 c1_tol at h = 1.1e-9, 1e-18, 1e-11, 1e-13, 5e-14" "c1_tol: 1e-11 1e-11 1e-12 1e-14 1e-11" "$PY" -c 'import lemma6b1_cover_M as L; print("c1_tol:", *(f"{L.c1_tol(h):.0e}" for h in ("1.1e-9", "1e-18", "1e-11", "1e-13", "5e-14")))'
C3C="$PY lemma6b1_cover_M.py c1check --M=3 --h=1.1e-9 --x=$P3 --tag=_cert"
expect_out 0 "6 c1check at the fundamental zero (h = 1.1e-9)" "every point inside its set: True" $C3C
expect_out 0 "6 mutation nov at the fundamental zero (h = 1.1e-9)" "every off-centre point outside: True" $C3C --mutate=nov
for z in 1 2; do
    RX=$RAW/I1079-macm3/h2/lemma6b1_runs_M3_exc$z
    if [ -f "$RX/ray.json" ]; then
        CX="$PY lemma6b1_cover_M.py c1check --M=3 --h=1e-11 --x=$(jsonkey "$RX/ray.json" x) --runsdir=$RX"
        expect_out 0 "6 c1check at excited zero $z (h = 1e-11)" "every point inside its set: True" $CX
        expect_out 0 "6 mutation nov at excited zero $z (h = 1e-11)" "every off-centre point outside: True" $CX --mutate=nov
        expect_out 3 "6 mutation nov at excited zero $z (h = 1e-11), the earlier fixed 1e-11 (not caught)" "every off-centre point outside: False" $CX --mutate=nov --c1tol=1e-11
    else
        echo "6 c1check controls at excited zero $z (3): SKIPPED, $RX/ray.json is missing (clone the raw-data repository, or set RAW)"
        skipped=$((skipped + 3))
    fi
done

mv "$T" "$D/last.txt"
if [ -n "${ONLY:-}" ]; then
    [ $bad = 0 ] && { echo "FIXED-POINT GUARDS (ONLY=$ONLY): the controls that ran are as expected"; exit 0; }
    echo "FIXED-POINT GUARDS (ONLY=$ONLY): SOME UNEXPECTED"; exit 1
fi
if [ $bad != 0 ]; then
    echo "FIXED-POINT GUARDS: SOME UNEXPECTED"; exit 1
elif [ $skipped != 0 ]; then
    echo "FIXED-POINT GUARDS: every control that ran is as expected, $skipped SKIPPED: not a full pass"; exit 2
fi
echo "FIXED-POINT GUARDS ALL AS EXPECTED"
exit 0
