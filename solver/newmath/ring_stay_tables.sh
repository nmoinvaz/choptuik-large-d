#!/usr/bin/env bash
# ring_stay_tables.sh END NEW: writes ring_stay_frame.csv, ring_stay_split.csv, ring_stay_exponent.csv, ring_stay_score.csv, ring_stay_waves.csv and ring_stay_waves_ends.csv
# (notes/RING_END.md section 7).  Run from the repository root.
#   END  the folder of the ring run (states D <= D_end as r1/samp, r4/samp; walks r1/walk_*/walk.csv)
#   NEW  the folder of the run above the end: forecast_sol1.csv, forecast_sol2.csv (written before any ray), r2/rays_sol{1,2}_N{1600,3200}.csv,
#        r4/forecast240_sol{1,2}.csv, r5/rays_sol{1,2}_nq240.csv
# The rays and the forecasts are made by the commands of NEW/README.md (ring_end.py rays, ring_stay.py forecast); this script reads them.
# Plain float64, no np.longdouble.  Two processes at most: the three slow commands run one after the other.
set -euo pipefail
END=${1:?folder of the ring run}; NEW=${2:?folder of the run above the end}
PY=${PY:-python3}; S=solver/newmath/ring_stay.py; T=solver/newmath; W=solver/newmath/ring_end_waves.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R1="--root1=$END/r1/samp"
$PY $S frame --N=1600 $R1 --out=$T/ring_stay_frame.csv
$PY $S split --N=1600 $R1 --out=$T/ring_stay_split.csv
$PY $S exponent --N=800 --K=12 $R1 --out=$T/ring_stay_exponent.csv
rm -f $T/ring_stay_score.csv
for s in 1 2; do
  $PY $S score $NEW/forecast_sol$s.csv $NEW/r2/rays_sol${s}_N1600.csv --out=$T/ring_stay_score.csv --append --config=N1600_nq160
  $PY $S score $NEW/forecast_sol$s.csv $NEW/r2/rays_sol${s}_N3200.csv --out=$T/ring_stay_score.csv --append --config=N3200_nq160
  $PY $S score $NEW/r4/forecast240_sol$s.csv $NEW/r5/rays_sol${s}_nq240.csv --out=$T/ring_stay_score.csv --append --config=N1600_nq240
done
$PY $W predict $T/ring_end_rings.csv --dirs=$END --lo=3.39 --deg=2,2,2 --mdeg=2 --Dend=3.462678 \
  --walk=$END/r1/walk_fine/walk.csv,$END/r1/walk_up/walk.csv,$END/r1/walk_fill/walk.csv \
  --rates=$T/wave_lobes_rates.csv --zeros=$T/wave_lobes_zeros.csv --out=$T/ring_stay_waves.csv --out_ends=$T/ring_stay_waves_ends.csv
