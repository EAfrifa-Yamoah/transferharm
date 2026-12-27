#!/usr/bin/env bash
# t12_queue.sh  run several harm-map experiments one after another on one worker.
# Usage: ./t12_queue.sh <worker> <n_workers> <experiment> [<experiment> ...]
worker=$1; nw=$2; shift 2
for exp in "$@"; do ./t11_drive.sh "$exp" "$worker" "$nw"; done
