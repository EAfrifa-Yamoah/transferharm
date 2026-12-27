#!/usr/bin/env bash
# t21_drive.sh  serial driver for uncertainty batches (E3, C3). Resumable.
# Usage: ./t21_drive.sh <experiment> <worker> <n_workers> [latent_scale]
exp=$1; worker=$2; nw=$3; ls=${4:-0.376}; i=0
for r in 0 1 2 3 4 5; do for n in 10 50 250; do
  if [ $((i % nw)) -eq "$worker" ]; then
    Rscript t20_run_uq_batch.R "$exp" "$r" "$n" "$ls" "../results/$exp/ls$ls" >> "../results/${exp}_worker${worker}.log" 2>&1
  fi
  i=$((i + 1))
done; done
echo "worker $worker finished $(date +%H:%M:%S)" >> "../results/${exp}_worker${worker}.log"
