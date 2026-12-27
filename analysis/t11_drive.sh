#!/usr/bin/env bash
# t11_drive.sh  serial driver for harm-map batches (E1, E1b, E1c, C1). Resumable: a batch
# whose CSV exists is skipped. Usage: ./t11_drive.sh <experiment> <worker> <n_workers>
# Order: realisations 0 and 1 first (the pilot, 10 datasets per cell), then 2 to 5.
exp=$1; worker=$2; nw=$3; i=0
for r in 0 1 2 3 4 5; do for ls in 1 0.376; do for s in 1 2 3 4 5; do
  if [ $((i % nw)) -eq "$worker" ]; then
    Rscript t10_run_batch.R "$exp" "$r" "$s" "$ls" "../results/$exp/ls$ls" >> "../results/${exp}_worker${worker}.log" 2>&1
  fi
  i=$((i + 1))
done; done; done
echo "worker $worker finished $(date +%H:%M:%S)" >> "../results/${exp}_worker${worker}.log"
