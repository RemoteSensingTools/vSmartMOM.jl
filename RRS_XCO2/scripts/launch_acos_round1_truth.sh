#!/usr/bin/env bash
set -euo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
script="$repo/RRS_XCO2/scripts/run_acos_round1_truth.jl"
out="$HOME/data/XCO2_RRS_sensitivity/new"
logdir="$out/logs"
mkdir -p "$logdir"

run_gpu() {
    local gpu=$1 label=$2
    shift 2
    flock -n "/tmp/$USER-acos-round1-gpu$gpu.lock" \
        env -u LD_LIBRARY_PATH -u CUDA_HOME CUDA_VISIBLE_DEVICES="$gpu" CUDA_DEVICE=0 \
        JULIA_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
        ROUND1_CHECK_SIF="$([[ "$label" == pilot-clear ]] && printf 1 || printf 0)" \
        ROUND1_CHECK_STORAGE="$([[ "$label" == pilot-aerosol ]] && printf 1 || printf 0)" \
        julia --startup-file=no --project="$out/env" "$script" "$@" \
        >> "$logdir/$label.log" 2>&1
}

case "${1:-}" in
    worker)
        shift
        run_gpu "$@"
        ;;
    coordinator)
        exec 9>"$out/coordinator.lock"
        flock -n 9 || { echo "A coordinator is already running"; exit 1; }
        echo "$(date -Is) Starting clear and SIF-on aerosol pilots"
        run_gpu 0 pilot-clear 3 & p0=$!
        run_gpu 1 pilot-aerosol 18 & p1=$!
        rc=0
        wait "$p0" || rc=1
        wait "$p1" || rc=1
        if (( rc != 0 )); then echo "A pilot failed; production not started"; exit 1; fi
        test -s "$out/acos19_003.nc"
        test -s "$out/acos19_018.nc"
        echo "$(date -Is) Pilots passed; dispatching 4 surface blocks"
        run_gpu 0 wurst-gpu0-urban $(seq 1 20) & w0=$!
        run_gpu 1 wurst-gpu1-rural $(seq 21 40) & w1=$!
        ssh -o BatchMode=yes -o ConnectTimeout=10 curry.gps.caltech.edu \
            bash "$0" worker 0 curry-gpu0-desert $(seq 41 60) & c0=$!
        ssh -o BatchMode=yes -o ConnectTimeout=10 curry.gps.caltech.edu \
            bash "$0" worker 1 curry-gpu1-forest $(seq 61 80) & c1=$!
        for pid in "$w0" "$w1" "$c0" "$c1"; do wait "$pid" || rc=1; done
        echo "$(date -Is) Production workers exited; status=$rc"
        exit "$rc"
        ;;
    *)
        echo "Usage: bash $0 coordinator | worker GPU LOG_LABEL SCENE_IDS..." >&2
        exit 2
        ;;
esac
