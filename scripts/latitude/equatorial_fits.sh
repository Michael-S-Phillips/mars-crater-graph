#!/bin/zsh
# Degradation fits to craters within 30 degrees of the equator (outputs/equatorial/). Run from the repo root:
#   PY=<python with requirements.txt> zsh scripts/latitude/equatorial_fits.sh
# Needs the simulation states in work/mesa/sim/ and the score table in work/. Takes about 2 hours on 14 cores.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONWARNINGS=ignore
O=work/mesa/fit; B=(--out $O --sims work/mesa/sim/arc30_1 work/mesa/sim/arc30_2 work/mesa/sim/arc30_3 --scores work/crater_state_1_100km_1027.csv.gz --lat 0,30 --area-n 3.558e7)
G=(--ke 50000,63000,79191,99661.8,125424,158000,200000 --kl 0.3,1,3,5,10,15,20,30,50,100,200 --ei 0,0.0025,0.005,0.01)
M=(--depths outputs/mesa/mesa_depths.parquet --d0c 0.358,0.515); P=(--d0c 0.306,0.532)
run() { t=eq_$1; shift; ${PY:-python} scripts/sim_score_fit.py $B --tag $t "$@" > $O/$t.log 2>&1; }
run mola5 $G & run mola5_20 $G --depth-bins 5,10,20 & run mola5_p90 $G $P & run mola5_20_p90 $G $P --depth-bins 5,10,20 &
run mola5b --depth-bins 5,10,20,362 --ke 50000,63000,79191,99661.8,125424,158000,200000,250000,316000,400000,500000 --kl 0.3,1,3,5,10,15,20,30,50,100,200 --ei 0,0.0025,0.005,0.01,0.02 &
run mesa5 $G $M & run mesa5_20 $G $M --depth-bins 5,10,20 & run mesa3 $G $M --depth-bins 3,5,10,20,362 & run mesa3_20 $G $M --depth-bins 3,5,10,20 & run mesa3_20_corr $G $M --depth-bins 3,5,10,20 --depth-scale 0.90,0.95,1 & wait
run mesa3_corr $G $M --depth-bins 3,5,10,20,362 --depth-scale 0.90,0.95,1,1 & run mesa3_fm80 $G $M --depth-bins 3,5,10,20,362 --fresh-median 0.80 & run mola5_clamp $G --calib clamp & run mesa3_clamp $G $M --depth-bins 3,5,10,20,362 --calib clamp &
run sens_ejfill $G --ejfill 1 & run sens_torn085 $G --d0 tornabene --fresh-median 0.85 & run sens_torn $G --d0 tornabene &
run sens_ramp --ramp 0.3 --tb 3.5,3.6,3.7 --ke 63000,99661.8,158000,250000 --kl 1,3,5,10,20,30 --ei 0,0.0025,0.005 &
run sens_tb --tb 3.6,3.65,3.7,3.75,3.8 --ke 50000,63000,79191,99661.8,158000 --kl 5,10,15 --ei 0.0025,0.005 & wait
run sens_linear --early linear --ke 1,1.5,2,3,4,5,6 --kl 1,3,5,10,20,30,50 --ei 0,0.0025,0.005,0.01 & run const --early linear --ke 1,2,3,4,5,6,8 --kl 0 --ei 0,0.0025,0.005,0.01,0.02,0.04 &
L=(--early linear --ke 2,3,4,5,6,8 --kl 3,5,10,15,20,30 --ei 0,0.0025,0.005)
run linear_mola5_p90 $L $P & run linear_mesa5 $L $M & run linear_mesa3_20 $L $M --depth-bins 3,5,10,20 & run linear_mola5_20 $L --depth-bins 5,10,20 &
run mixed --ee 0,1,2,3 --ke 1,16000,32000,50000,63000 --kl 5,10,15 --ei 0.0025,0.005 & wait
cp $O/sim_score_fit_eq_*.json outputs/equatorial/
