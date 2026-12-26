#!/bin/bash
# mode_cut_ball.sh: the whole of criterion (**) for one head of solution 2 in ball arithmetic, resumable (#361, proof/A_all_modes_cut.md section 9).
#
#   solver/inner_conv/mode_cut_ball.sh CENTRE.json RAWDIR J N [PROCS]
#
# RAWDIR is a task folder of the raw-data repository (I<issue>-<machine>/); every checkpoint is written there: cache.npz (the ball profile),
# steps/step_KKKK.txt (one enclosed Taylor step each), steps/M.txt, rows.npz, eta.npz, cb_*.npz.  Run it again after a crash: finished stages are read back.
# One head at J = 80, N = 101: about 1.5 GB per process, PROCS forked processes (fork shares the matrices).  Do not run it with more processes than the machine has cores.
# K, NTH, M_ORDER, PREC, SPREC, PPREC and CSV and LABEL can be set in the environment (a test at a small size: K=64 NTH=64 M_ORDER=36 SPREC=128, J = 30, N = 41).
# Settings of the note's section 3 (H2 radius 1.37e-20, H3 decay 0.8, a_f = 0.2, tail times 2e4, kappa 1e-4 where there is no radius); K = 256 steps, 1280 profile cells (5 per step), Taylor order M_ORDER (40), the steps at SPREC bits (96), everything else at PREC bits (128).
set -eo pipefail
CENTRE=$1; RAW=$2; J=$3; N=$4; PROCS=${5:-4}
K=${K:-256}; NTH=${NTH:-1280}; M_ORDER=${M_ORDER:-40}; PREC=${PREC:-128}; SPREC=${SPREC:-96}; PPREC=${PPREC:-96}; LABEL=${LABEL:-sol2_cert}; PCSV=${PCSV:-$(cd "$(dirname "$0")" && pwd)/data/mode_cut_ball_profile.csv}; CSV=${CSV:-$(cd "$(dirname "$0")" && pwd)/data/mode_cut_ball.csv}
HERE=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$RAW/steps_J${J}_N${N}"
[ -f "$RAW/README.md" ] || printf '# %s: mode_cut_ball checkpoints (J %s, N %s)\n\n%s\nhttps://github.com/nmoinvaz/choptuik-large-d/issues/361\n' "$(basename "$RAW")" "$J" "$N" "$(hostname)" > "$RAW/README.md"
if [ ! -f "$RAW/cache_J${J}.npz" ]; then
  nice -n 10 python3 "$HERE/mode_cut_ball.py" profile "$CENTRE" --Js=$J --JM=128 --NUc=90 --nth=$NTH --af=0.2 --q=0.8 --abs=1.37e-20 --tailmult=2e4 --kappa=1e-4 \
      --sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6 --Ns=$N --pprec=$PPREC --procs=$PROCS --csv="$PCSV" --label="$LABEL" --out="$RAW/cache_J${J}.npz" 2>&1 | tee "$RAW/profile_J${J}.log"
fi
nice -n 10 python3 "$HERE/mode_cut_ball.py" run "$CENTRE" --J=$J --N=$N --K=$K --m=$M_ORDER --prec=$PREC --sprec=$SPREC --procs=$PROCS --want=5 --cache="$RAW/cache_J${J}.npz" \
    --dir="$RAW/steps_J${J}_N${N}" --csv="$CSV" --label="$LABEL" 2>&1 | tee -a "$RAW/run_J${J}_N${N}.log"
