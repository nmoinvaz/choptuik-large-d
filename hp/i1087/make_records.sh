#!/bin/bash
# #1087: the three full solves' records, by hp/ladder_record.py from each point's files, in make_records.sh's recipe
# (I1098 ladder_records): the tail's final state, the tail's release_ls.jsonl, --start the tail's M 48 input, the k* stage's
# gain and kstar.json, and the M cross-check taken from the tail's own h13 re-converge (its first record's dDelta_full is
# the M 32 to 48 shift at kfree 13; the second's is the pending at release).
#
#     bash hp/i1087/make_records.sh RAWDIR/I1087-mm5 [D ...]      (default D: 263 265.08 267)
#
# HP overrides the code directory (the runs' own: mm5's ~/Source/choptuik-1087/hp at d40a9c62, with PYTHONPATH the fastmul7
# site). Writes RAWDIR/I1087-mm5/D<D>/record.jsonl (replaced) and prints each record's Delta and err_sum. PYTHONPATH must give an
# hpkernel with form S (for form_s.py's import). Stops on the first point whose files are missing.
{
HP=${HP:-$(cd "$(dirname "$0")/.." && pwd)}
R=$1; shift
PY=${PY:-python3}
[ -d "$R" ] || { echo "usage: make_records.sh RAW/I1087-mm5 [D ...]"; exit 1; }
DS=${*:-263 265.08 267}
for d in $DS; do
  P=$R/D$d
  KMAX=$(ls $P/tail/release_ls_h*_D*.0000.npz 2>/dev/null | grep -v _step | sed 's/.*release_ls_h\([0-9]*\)_.*/\1/' | sort -n | tail -1)
  FINAL=$(ls $P/tail/release_ls_h${KMAX}_D*.0000.npz | grep -v _step)
  [ -s "$FINAL" ] && [ -s "$P/kstar/kstar.json" ] && [ -s "$P/tail/h13_M48.npz" ] || { echo "D$d: tail or kstar files missing"; exit 1; }
  GAIN=$($PY -c "import json,sys; print(json.load(open('$P/kstar/kstar.json'))['gain'])")
  read -r MSHIFT MPEND < <($PY - "$P/tail/release_ls.jsonl" <<'EOF'
import json, sys
rows = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
a = [r for r in rows if r["harm"] == 13]
print(f"{abs(a[0]['dDelta_full']):.4e} {a[1]['dDelta_full']:+.2e}")
EOF
)
  rm -f "$P/record.jsonl.new"
  $PY $HP/ladder_record.py $FINAL $P/record.jsonl.new $P/tail/release_ls.jsonl --start $P/tail/h13_M48.npz \
    --kstar 15 --gain $GAIN --kstar_json $P/kstar/kstar.json \
    --xcheck "M|$MSHIFT|the h13 re-converge at M 48 from the M 32 h13 state resampled (Delta kept) moved Delta by this, the M 32 to 48 shift at kfree 13 as measured, its own pending at release $MPEND (I1087-mm5/D$d/tail)" \
    --note "D $d full solve of #1087 on mm5: ladder_new.sh, the jump, h5-h11 and h13 at M 32, h13 resampled to M 48 and re-converged, then the tail through h$KMAX, and the k* stage (D$d/kstar)" || exit 1
  mv -f "$P/record.jsonl.new" "$P/record.jsonl"
  $PY -c "
import json
r = [json.loads(l) for l in open('$P/record.jsonl') if l.strip()][-1]
print('D$d', 'Delta', r['Delta'], 'err_sum', r.get('err_sum'))
"
done
exit
}
