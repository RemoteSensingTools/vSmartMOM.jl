#!/usr/bin/env bash
set -euo pipefail

case ${1:-} in
    clear|aerosol) role=$1 ;;
    *) printf 'usage: %s clear|aerosol STATUS_DIR\n' "$0" >&2; exit 2 ;;
esac
status=${2:?missing validation status directory}
test -d "$status"
base=${ROUND1_OUT:-"$HOME/data/XCO2_RRS_sensitivity/new"}
here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
gpu=${ROUND1_PHYSICAL_GPU:-0}
export ROUND1_OUT="$base"
export JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

run_gpu() {
    flock -n "/tmp/$USER-acos-round1-gpu$gpu.lock" \
        env -u LD_LIBRARY_PATH -u CUDA_HOME CUDA_VISIBLE_DEVICES="$gpu" CUDA_DEVICE=0 \
        julia --startup-file=no --project="$base/env" -e '
            using CUDA
            cache = mktempdir(; prefix="acos-round1-retrieval-gpu-")
            Core.eval(CUDA.GPUCompiler, :(compile_cache = $cache))
            file = popfirst!(ARGS)
            include(file)
            main(ARGS)
        ' "$here/run_acos_round1_retrievals.jl" "$@"
}

trap 'printf "%s validation/fit worker exited unsuccessfully\n" "$(date -Is)" > "$status/$role.failed"' ERR
printf '%s %s validation on %s GPU %s\n' "$(date -Is)" "$role" "$(hostname)" "$gpu"
if [[ "$role" == clear ]]; then
    run_gpu validate 1
    touch "$status/clear.passed"
else
    run_gpu validate 18
    touch "$status/aerosol.passed"
    start=$SECONDS
    until [[ -f "$status/clear.passed" ]]; do
        if [[ -f "$status/clear.failed" ]] || (( SECONDS-start > 14400 )); then
            printf '%s Clear check not passed. No fits started.\n' "$(date -Is)" >&2
            exit 1
        fi
        sleep 15
    done
    printf '%s Both Jacobian checks passed; refreshing paired observations.\n' "$(date -Is)"
    julia --startup-file=no --project="$base/env" "$here/instrument/build_acos_round1_observations.jl"
    printf '%s Launching uncorrected and 1.1 fits on %s GPU %s.\n' "$(date -Is)" "$(hostname)" "$gpu"
    run_gpu fit
fi
