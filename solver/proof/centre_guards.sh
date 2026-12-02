#!/bin/bash
# The centre guards of lemma 6a and of the 6b_1 covering check (#185), each with the verdict it must give.
# From solver/proof/. RAW is the raw-data clone (git clone https://github.com/nmoinvaz/choptuik-large-d-raw, default
# ../../../choptuik-large-d-raw), for the box files of I103 and the backward enclosures of I103 and I195.
# Exit 0 if every verdict is as expected.
PY=${PY:-python3}
RAW=${RAW:-../../../choptuik-large-d-raw}
bad=0
T=$(mktemp)
expect() {      # expect <exit status wanted> <label> <command ...>
    local want=$1 label=$2; shift 2
    "$@" > "$T" 2>&1; local rc=$?
    local ok=OK; [ "$rc" = "$want" ] || { ok=UNEXPECTED; bad=1; }
    echo "$label: exit $rc (wanted $want) $ok   $(tail -1 "$T" | cut -c1-150)"
}
offby1() {      # the last digit of the last decimal string raised by one (mod 10)
    "$PY" -c "import sys; p = sys.argv[1].split(','); p[-1] = p[-1][:-1] + str((int(p[-1][-1]) + 1) % 10); print(','.join(p))" "$1"
}
jsonkey() {     # jsonkey <file> <key>: the strings of a list-valued key, comma separated
    "$PY" -c "import json, sys; print(','.join(json.load(open(sys.argv[1]))[sys.argv[2]]))" "$1" "$2"
}

# lemma 6a: lemma6_jump_M.py --check-centre stops after the centre guard
P5=$(jsonkey data/A_M2_6a_M5_1e-10.json p)
expect 0 "centre selftest" "$PY" lemma6_jump_M.py --centre-selftest
expect 1 "6a, M = 5 box file without x, no --x (I103's file)" "$PY" lemma6_jump_M.py --M=5 --box=$RAW/I103-macm3/A_M2_6a_M5_sub1e-18.json --check-centre
expect 1 "6a, M = 5 box file without x, no --x (data/)" "$PY" lemma6_jump_M.py --M=5 --box=data/A_M2_6a_M5_1e-10.json --check-centre
expect 0 "6a, M = 5 box file, --x = its p" "$PY" lemma6_jump_M.py --M=5 --box=data/A_M2_6a_M5_1e-10.json --x=$P5 --check-centre
expect 1 "6a, M = 5 box file, --x one digit off its p" "$PY" lemma6_jump_M.py --M=5 --box=data/A_M2_6a_M5_1e-10.json --x=$(offby1 $P5) --check-centre
expect 0 "6a, M = 3 box file with x = p" "$PY" lemma6_jump_M.py --M=3 --box=data/A_M_6a_M3_1e-10_in.json --check-centre

# the covering check: ray.json's centre against the centre in force
P3=$(jsonkey lemma6b1_runs_M3_cert/ray.json x)
expect 0 "6b1 check, M = 3 certificate runs, --x = ray.json's x" "$PY" lemma6b1_cover_M.py check --M=3 --h=1.1e-9 --tag=_cert --x=$P3
expect 3 "6b1 check, --x one digit off ray.json's x" "$PY" lemma6b1_cover_M.py check --M=3 --h=1.1e-9 --tag=_cert --x=$(offby1 $P3)
expect 3 "6b1 check, no --x (the stored zero in force)" "$PY" lemma6b1_cover_M.py check --M=3 --h=1.1e-9 --tag=_cert

# b_float.py: the exit status follows the p^ flow only (the 1e-20w sub-box, B rerun at p^ by I195, B at x^ by I103)
BF="$PY review_39/b_float.py --box=$RAW/I103-macm3/A_M2_6a_M5_sub1e-20w.json"
expect 0 "b_float, B at p^ (x^ flow 1.51 radii out, for information)" $BF --B=$RAW/I195-win2/B_M5_sub1e-20w_phat.json
expect 3 "b_float, B at x^ (the p^ flow 1.41 radii out)" $BF --B=$RAW/I103-macm3/B_M5_sub1e-20w.json
expect 0 "b_float --mutate=w (wf + 1e-6 must put the p^ flow outside B)" $BF --B=$RAW/I195-win2/B_M5_sub1e-20w_phat.json --mutate=w
rm -f "$T"
[ $bad = 0 ] && echo "CENTRE GUARDS ALL AS EXPECTED" || echo "CENTRE GUARDS: SOME UNEXPECTED"
exit $bad
